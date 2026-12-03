# -*- coding: utf-8 -*-

# =============================================================================
# STANDARD IMPORTS
# =============================================================================
import datetime
import math
import gc
import re

from pathlib import Path
from itertools import product
from copy import deepcopy

# =============================================================================
# CUSTOM IMPORTS
# =============================================================================
import nrn_helpers
import stimulation
import geometry
import time_series_logging as ts_log
import checkpoints as chkpts

# =============================================================================
# PARAMETER SWEEPS
# =============================================================================


def _make_parameter_value_tag(value) -> str:
    """
    Convert a parameter value into a filesystem-safe name component.

    Examples
    --------
    1e-6       -> 1p000000em06
    0.25       -> 2p500000em01
    "control"  -> control
    True       -> true
    """
    if isinstance(value, bool):
        return str(value).lower()

    if isinstance(value, (int, float)):
        numeric_value = float(value)

        if not math.isfinite(numeric_value):
            raise ValueError(
                f"Sweep parameter values must be finite; received {value}"
            )

        return (
            f"{numeric_value:.6e}"
            .replace("+", "")
            .replace("-", "m")
            .replace(".", "p")
        )

    value_tag = str(value).strip()

    if not value_tag:
        raise ValueError(
            "Sweep parameter values cannot produce an empty name"
        )

    return re.sub(
        pattern=r"[^A-Za-z0-9_-]+",
        repl="_",
        string=value_tag,
    )


def expand_simulation_parameter_sweeps(
    simulations: list[dict],
) -> list[dict]:
    """
    Expand simulations containing `parameter_sweep` into separate
    simulation dictionaries.

    Input example
    -------------
    {
        "name": "ap_velocity",
        "parameter_sweep": {
            "xg": [1e-7, 1e-6, 1e-5]
        }
    }

    Output
    ------
    Three simulation dictionaries, each containing:

        simulation["model_parameters"]["xg"]

    Simulations without `parameter_sweep` are copied once unchanged.

    If multiple parameters are supplied, all combinations are generated.
    """
    expanded_simulations = []

    for simulation in simulations:
        parameter_sweep = simulation.get("parameter_sweep")

        if not parameter_sweep:
            copied_simulation = deepcopy(simulation)
            copied_simulation.pop("parameter_sweep", None)
            expanded_simulations.append(copied_simulation)
            continue

        if not isinstance(parameter_sweep, dict):
            raise TypeError(
                "'parameter_sweep' must be a dictionary in simulation "
                f"'{simulation.get('name', '<unnamed>')}'"
            )

        parameter_names = []
        parameter_value_lists = []

        for parameter_name, parameter_values in parameter_sweep.items():
            if not isinstance(parameter_name, str) or not parameter_name:
                raise ValueError(
                    "Every parameter_sweep key must be a nonempty string"
                )

            if not isinstance(parameter_values, list):
                raise TypeError(
                    f"parameter_sweep['{parameter_name}'] must be a list"
                )

            if not parameter_values:
                raise ValueError(
                    f"parameter_sweep['{parameter_name}'] cannot be empty"
                )

            parameter_names.append(parameter_name)
            parameter_value_lists.append(parameter_values)

        base_simulation_name = simulation.get("name")

        if not base_simulation_name:
            raise ValueError(
                "Every simulation with a parameter sweep must have a name"
            )

        for parameter_values in product(*parameter_value_lists):
            expanded_simulation = deepcopy(simulation)

            # The expanded job should no longer be interpreted as a sweep.
            expanded_simulation.pop("parameter_sweep", None)

            selected_parameters = dict(
                zip(parameter_names, parameter_values)
            )

            existing_model_parameters = expanded_simulation.get(
                "model_parameters",
                {},
            )

            if not isinstance(existing_model_parameters, dict):
                raise TypeError(
                    f"'model_parameters' must be a dictionary in simulation "
                    f"'{base_simulation_name}'"
                )

            expanded_simulation["model_parameters"] = {
                **existing_model_parameters,
                **selected_parameters,
            }

            expanded_simulation["base_simulation_name"] = (
                base_simulation_name
            )

            name_parts = []

            for parameter_name, parameter_value in selected_parameters.items():
                value_tag = _make_parameter_value_tag(parameter_value)

                name_parts.append(
                    f"{parameter_name}_{value_tag}"
                )

            expanded_simulation["name"] = (
                f"{base_simulation_name}__"
                + "__".join(name_parts)
            )

            expanded_simulations.append(expanded_simulation)

    return expanded_simulations

# =============================================================================
# RUN SIMULATION JOB
# =============================================================================


def run_job(job):
    job_id = job["job_id"]
    simulation = job["simulation"]
    fiber_spec = job["fiber"]
    neuron_root = Path(job["neuron_root"])
    output_dir = Path(job["output_dir"])

    simulation_name = simulation["name"]
    fiber_name = fiber_spec["name"]
    fiberType = fiber_spec["fiberType"]

    print(
        f"Worker {job_id} started the {simulation_name} simulation on "
        f"the {fiber_name} fiber at {datetime.datetime.now()}."
    )

    # ------------------------------------------------------------------
    # IMPORT SEPARATE NEURON INTERPRETER
    # ------------------------------------------------------------------

    from neuron import h

    # ------------------------------------------------------------------
    # LOAD HOC FILES AND MECHANISMS
    # ------------------------------------------------------------------

    nrn_helpers.load_key_hoc_files(h=h, neuron_root=neuron_root)
    nrn_helpers.load_mechanism_libraries(
        h=h,
        fiber_spec=fiber_spec,
        neuron_root=neuron_root,
    )

    # ------------------------------------------------------------------
    # BUILD FIBER
    # ------------------------------------------------------------------
    fiber = nrn_helpers.create_fiber_from_hoc_file_template(
        h=h,
        fiber_spec=fiber_spec,
        neuron_root=neuron_root,
        job_id=job_id,
    )

    model_parameters = simulation.get(
        "model_parameters",
        {},
    )

    xg = model_parameters.get("xg")

    if xg is not None:
        xg = float(xg)

        if not math.isfinite(xg) or xg < 0.0:
            raise ValueError(
                f"Worker {job_id}: invalid xg={xg}"
            )

        n_comps = int(fiber.N_comps)

        for comp_id in range(n_comps):
            sec = nrn_helpers.get_comp_sec(
                fiber=fiber,
                comp_id=comp_id,
                fiberType=fiber_spec["fiberType"],
            )

            if h.ismembrane("extracellular", sec=sec):
                for seg in sec:
                    seg.xg[0] = xg

    # ------------------------------------------------------------------
    # SET TIMING OPTIONS
    # ------------------------------------------------------------------
    tstop_ms = nrn_helpers.set_timing_options(
        h=h,
        simulation=simulation,
    )

    # ------------------------------------------------------------------
    # ADD STIMULATION
    # ------------------------------------------------------------------
    if simulation["stimulation"]["injected_pulses"].get("enabled", False):

        if (simulation["stimulation"]["injected_pulses"]
                .get("get_inj_amp_from_fiber", True)):
            try:
                inj_amp = fiber_spec["injectedStimOpts"]["amp_nA"]
            except (KeyError, TypeError) as exc:
                raise ValueError(
                    f"Worker {job_id}: get_inj_amp_from_fiber is enabled, but "
                    "fiber_spec must contain fiber_spec['injectedStimOpts']"
                    "['amp_nA']."
                ) from exc
        else:
            inj_amp = (simulation["stimulation"]["injected_pulses"]
                       .get("if_not_inj_pulse_amp_nA", 5.0))

        inj_width = (simulation["stimulation"]["injected_pulses"]
                     .get("pulse_width_ms", 0.5))

        inj_delay = (simulation["stimulation"]["injected_pulses"]
                     .get("pulse_delay_ms", 2.0))

        inj_period = (simulation["stimulation"]["injected_pulses"]
                      .get("pulse_period_ms", 500.0))

        pulse_phase1_stim = stimulation.add_inj_pulsatile_stim(
            h=h,
            fiber=fiber,
            fiberType=fiber_spec["fiberType"],
            inj_comp_id=fiber_spec["injectedStimOpts"]["comp_id"],
            inj_amp=inj_amp,
            inj_width=inj_width,
            inj_delay=inj_delay,
            inj_period=inj_period,
            tstop_ms=tstop_ms,
            job_id=job_id,
        )

        inj_delay = inj_delay+inj_width

        inj_width = float(inj_width) * 20

        inj_amp = -float(inj_amp) / 20

        pulse_phase2_stim = stimulation.add_inj_pulsatile_stim(
            h=h,
            fiber=fiber,
            fiberType=fiber_spec["fiberType"],
            inj_comp_id=fiber_spec["injectedStimOpts"]["comp_id"],
            inj_amp=inj_amp,
            inj_width=inj_width,
            inj_delay=inj_delay,
            inj_period=inj_period,
            tstop_ms=tstop_ms,
            job_id=job_id,
        )

    if simulation["stimulation"]["extracellular_stim"].get("enabled", False):
        stimulation.add_extracellular_dc_stim(
            h=h,
            fiber=fiber,
            fiber_spec=fiber_spec,
            simulation=simulation,
            job_id=job_id,
        )

    # ------------------------------------------------------------------
    # SAVE TIME INVARIANT PARAMETERS
    # ------------------------------------------------------------------
    geometry.save_time_invariant_parameters_if_missing(
        fiber=fiber,
        fiberType=fiberType,
        job_name=job["job_name"],
        job_dir=output_dir,
    )

    # ------------------------------------------------------------------
    # SETUP DATA LOGGERS
    # ------------------------------------------------------------------
    save_settings = simulation.get("save_settings", {})
    time_series_settings = save_settings.get("time_series_loggers", {})

    sparse_logger_enable, sparse_sample_dt = (
        ts_log.get_sparse_logger_settings(
            time_series_settings.get("sparse_logger", {})
        )
    )
    dense_settings = time_series_settings.get("dense_logger", {})
    dense_logger_enable, dense_sample_dt = (
        ts_log.get_dense_logger_settings(dense_settings)
    )

    sampling_manager = ts_log.make_sampling_manager(
        h=h,
        dense_settings=dense_settings,
        fiber=fiber,
        fiberType=fiberType,
        simulation_name=simulation_name,
    )

    time_series_watch = None
    if sparse_logger_enable or dense_logger_enable:
        time_series_watch = ts_log.make_time_series_watch(
            fiber=fiber,
            fiberType=fiberType,
            fiber_spec=fiber_spec,
        )

    checkpoint_settings = save_settings.get("checkpoints", {})
    checkpoint_watch = chkpts.make_checkpoint_watch(
        fiber=fiber,
        fiberType=fiberType,
    )

    # ------------------------------------------------------------------
    # INITIALIZE NEW OR RESTARTED SIMULATION
    # ------------------------------------------------------------------
    start_info = initialize_or_restore(h=h, job=job)

    if sampling_manager is not None:
        sampling_manager.begin_logging()

    # ------------------------------------------------------------------
    # RUN SIMULAITON
    # ------------------------------------------------------------------
    run_simulation(
        h=h,
        tstop_ms=tstop_ms,
        output_dir=output_dir,
        simulation=simulation,
        checkpoint_settings=checkpoint_settings,
        checkpoint_watch=checkpoint_watch,
        time_series_watch=time_series_watch,
        sampling_manager=sampling_manager,
        sparse_logger_enable=sparse_logger_enable,
        dense_logger_enable=dense_logger_enable,
        sparse_sample_dt=sparse_sample_dt,
        dense_sample_dt=dense_sample_dt,
        start_info=start_info,
        job_id=job_id
    )

    # ------------------------------------------------------------------
    # COMPLETE
    # ------------------------------------------------------------------
    complete_file = output_dir / "COMPLETE"
    complete_file.write_text("complete\n", encoding="utf-8")

    print(
        f"Worker {job_id} completed the {simulation_name} simulation on "
        f"the {fiber_name} fiber at {datetime.datetime.now()}."
    )

    return {
        "job_id": job_id,
        "status": "complete",
    }


# =============================================================================
# INITIALIZE OR RESTORE
# =============================================================================
def initialize_or_restore(h, job):
    h.finitialize()
    job_id = job["job_id"]

    if not job.get("continue_from_checkpoint", False):
        print(
            f"Worker {job_id}: Starting new simulation at "
            f"{datetime.datetime.now()}."
        )
        return {
            "restarted": False,
            "start_time_ms": float(h.t),
            "checkpoint_number": 0,
        }

    state_path = Path(job["restart_state_file"]).resolve()

    if not state_path.is_file():
        raise FileNotFoundError(
            f"Restart state file does not exist: {state_path}"
        )

    save_state = h.SaveState()
    state_file = h.File(state_path.as_posix())
    save_state.fread(state_file)
    save_state.restore()

    expected_time = float(job["restart_time_ms"])

    if not math.isclose(
        float(h.t),
        expected_time,
        rel_tol=0.0,
        abs_tol=1e-4,
    ):
        raise RuntimeError(
            f"Restored time is {float(h.t)} ms, but the checkpoint "
            f"filename indicates {expected_time} ms."
        )

    h.fcurrent()
    start_time_ms = float(h.t)
    checkpoint_number = int(job["restart_checkpoint_number"])

    print(
        f"Worker {job_id} restarted from checkpoint "
        f"{checkpoint_number} at t={start_time_ms} ms at "
        f"{datetime.datetime.now()}."
    )

    return {
        "restarted": True,
        "start_time_ms": start_time_ms,
        "checkpoint_number": checkpoint_number,
    }


# =============================================================================
# RUN SIMULATION
# =============================================================================
def run_simulation(
    h,
    tstop_ms,
    output_dir,
    simulation,
    checkpoint_settings,
    checkpoint_watch,
    time_series_watch,
    sampling_manager,
    sparse_logger_enable,
    dense_logger_enable,
    sparse_sample_dt,
    dense_sample_dt,
    start_info,
    job_id
):

    TIME_TOL_MS = max(float(h.dt), 1e-5)

    start_ms = float(h.t)
    tstop_ms = float(tstop_ms)

    if tstop_ms < start_ms - 1e-9:
        raise ValueError(
            f"Simulation stop time {tstop_ms} ms precedes restored time "
            f"{start_ms} ms."
        )

    checkpoints_dir = Path(output_dir) / "checkpoints"
    checkpoint_number = int(start_info["checkpoint_number"])

    if not start_info["restarted"]:
        checkpoint_dir = chkpts.prepare_checkpoint_dir(
            checkpoints_dir=checkpoints_dir,
            checkpoint_number=checkpoint_number,
        )
        chkpts.save_checkpoint(
            h=h,
            checkpoint_dir=checkpoint_dir,
            watch=checkpoint_watch,
        )
        chkpts.mark_checkpoint_complete(checkpoint_dir=checkpoint_dir,
                                        job_id=job_id,
                                        checkpoint_number=checkpoint_number,
                                        time_ms=float(h.t))

    targets = chkpts.make_checkpoint_targets(
        start_ms=start_ms,
        stop_ms=tstop_ms,
        start_checkpoint_number=checkpoint_number,
        simulation=simulation,
        time_tol_ms=TIME_TOL_MS,
    )

    for target_ms in targets:
        checkpoint_number += 1
        checkpoint_dir = chkpts.prepare_checkpoint_dir(
            checkpoints_dir=checkpoints_dir,
            checkpoint_number=checkpoint_number,
        )

        recorders = None
        mode_intervals = []

        if time_series_watch:
            ts_log.prepare_time_series_tmp_files(
                checkpoint_dir=checkpoint_dir,
                watch=time_series_watch,
            )

            initial_mode = ts_log.get_sampling_mode(sampling_manager)
            initial_logger_enabled, initial_sample_dt = (
                ts_log.get_mode_logger_settings(
                    mode=initial_mode,
                    sparse_logger_enable=sparse_logger_enable,
                    dense_logger_enable=dense_logger_enable,
                    sparse_sample_dt=sparse_sample_dt,
                    dense_sample_dt=dense_sample_dt,
                )
            )

            enabled_sample_dts = []
            if sparse_logger_enable:
                enabled_sample_dts.append(float(sparse_sample_dt))
            if dense_logger_enable:
                enabled_sample_dts.append(float(dense_sample_dt))

            if enabled_sample_dts:
                base_sample_dt = min(enabled_sample_dts)
                recorders = ts_log.make_time_series_recorders(
                    h=h,
                    watch=time_series_watch,
                    start_ms=float(h.t),
                    stop_ms=target_ms,
                    sample_dt=base_sample_dt,
                )

                mode_intervals.append(
                    ts_log.make_mode_interval(
                        start_ms=float(h.t),
                        mode=initial_mode,
                        logger_enabled=initial_logger_enabled,
                        sample_dt=initial_sample_dt,
                    )
                )

        previous_t = float(h.t)

        while float(h.t) < target_ms - TIME_TOL_MS:
            previous_t = float(h.t)

            h.stoprun = 0
            h.continuerun(target_ms)

            current_t = float(h.t)

            transition_pending = (
                sampling_manager is not None
                and bool(sampling_manager.transition_pending)
            )

            if transition_pending:
                transition_time_ms = current_t

                ts_log.close_mode_interval(
                    intervals=mode_intervals,
                    stop_ms=transition_time_ms,
                )

                new_mode = ts_log.get_sampling_mode(sampling_manager)

                new_logger_enabled, new_sample_dt = (
                    ts_log.get_mode_logger_settings(
                        mode=new_mode,
                        sparse_logger_enable=sparse_logger_enable,
                        dense_logger_enable=dense_logger_enable,
                        sparse_sample_dt=sparse_sample_dt,
                        dense_sample_dt=dense_sample_dt,
                    )
                )

                mode_intervals.append(
                    ts_log.make_mode_interval(
                        start_ms=transition_time_ms,
                        mode=new_mode,
                        logger_enabled=new_logger_enabled,
                        sample_dt=new_sample_dt,
                    )
                )

                sampling_manager.acknowledge_transition()
                h.stoprun = 0

            if (
                current_t < target_ms - TIME_TOL_MS
                and current_t <= previous_t + TIME_TOL_MS
            ):
                raise RuntimeError(
                    f"continuerun() made no progress while targeting "
                    f"{float(target_ms):.12f} ms. "
                    f"Previous t={previous_t:.12f} ms, "
                    f"current t={current_t:.12f} ms."
                )

        actual_t = float(h.t)
        remaining_ms = float(target_ms) - actual_t

        if remaining_ms > TIME_TOL_MS:
            raise RuntimeError(
                f"continuerun() stopped at {actual_t:.12f} ms "
                f"before the requested target {float(target_ms):.12f} ms "
                f"(remaining difference: {remaining_ms:.12g} ms)."
            )

        if time_series_watch:
            ts_log.close_mode_interval(
                intervals=mode_intervals,
                stop_ms=float(h.t),
            )

            ts_log.write_time_series_recorder_data(
                checkpoint_dir=checkpoint_dir,
                recorders=recorders,
                intervals=mode_intervals,
            )

            ts_log.stop_time_series_recorders(recorders)
            recorders = None

            ts_log.finalize_time_series_files(
                checkpoint_dir=checkpoint_dir,
                watch=time_series_watch,
            )

        if (
            sampling_manager is not None
            and bool(sampling_manager.transition_pending)
        ):
            raise RuntimeError(
                f"Sampling transition remained pending immediately before "
                f"checkpoint {checkpoint_number} at "
                f"h.t={float(h.t):.15f} ms."
            )

        recorders = None
        gc.collect()
        chkpts.save_checkpoint(
            h=h,
            checkpoint_dir=checkpoint_dir,
            watch=checkpoint_watch,
        )

        chkpts.mark_checkpoint_complete(
            checkpoint_dir=checkpoint_dir,
            job_id=job_id,
            checkpoint_number=checkpoint_number,
            time_ms=float(h.t),
        )

        if (
            sampling_manager is not None
            and bool(sampling_manager.post_checkpoint_dense_enabled)
            and float(h.t) < tstop_ms - 1e-9
        ):
            sampling_manager.begin_logging()
