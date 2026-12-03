# -*- coding: utf-8 -*-

# =============================================================================
# STANDARD IMPORTS
# =============================================================================
import csv
import os

import numpy as np

from pathlib import Path
from collections import OrderedDict

# =============================================================================
# CUSTOM IMPORTS
# =============================================================================
import nrn_helpers

# =============================================================================
# GET LOGGER SETTINGS
# =============================================================================
def get_sparse_logger_settings(sparse_settings):
    return (
        bool(sparse_settings.get("enabled", False)),
        float(sparse_settings.get("sparse_sampling_dt_ms", 0.1)),
    )


def get_dense_logger_settings(dense_settings):
    return (
        bool(dense_settings.get("enabled", False)),
        float(dense_settings.get("dense_sampling_dt_ms", 0.005)),
    )


def get_mode_logger_settings(
    mode,
    sparse_logger_enable,
    dense_logger_enable,
    sparse_sample_dt,
    dense_sample_dt,
):
    if mode == "dense":
        return bool(dense_logger_enable), float(dense_sample_dt)

    return bool(sparse_logger_enable), float(sparse_sample_dt)


# =============================================================================
# CONFIGURE SAMPLING MANAGER
# =============================================================================
def make_sampling_manager(h, dense_settings, fiber, fiberType, simulation_name):
    if not dense_settings.get("enabled", False):
        return None

    dense_triggers = dense_settings.get("triggers", {})
    checkpoint_trigger_enable = dense_triggers.get(
        "checkpoint", {}
    ).get("enabled", False)
    threshold_trigger_enable = dense_triggers.get(
        "vm_threshold", {}
    ).get("enabled", False)

    if not (checkpoint_trigger_enable or threshold_trigger_enable):
        raise RuntimeError(
            f"Simulation {simulation_name} enabled dense logging but did "
            "not enable any triggers. For continuous dense logging, use "
            "the sparse logger with the desired sampling interval."
        )

    dense_duration = float(
        dense_settings.get("dense_sampling_period_ms", 200.0)
    )
    dense_threshold_v = float(
        dense_triggers.get("vm_threshold", {}).get("threshold_mV", 0.0)
    )

    sampling_manager = h.SamplingManager(
        dense_duration,
        dense_threshold_v,
    )
    sampling_manager.configure(
        1,
        int(checkpoint_trigger_enable),
        int(threshold_trigger_enable),
    )

    if threshold_trigger_enable:
        for comp_id in range(int(fiber.N_comps)):
            sec = nrn_helpers.get_comp_sec(
                fiber=fiber,
                comp_id=comp_id,
                fiberType=fiberType,
            )
            sampling_manager.add_watch(h.SectionRef(sec=sec))

    h.fm_install_sampling_manager(sampling_manager)
    return sampling_manager


def get_sampling_mode(sampling_manager):
    if sampling_manager is not None and bool(sampling_manager.dense_mode_active):
        return "dense"

    return "sparse"


# =============================================================================
# TIME SERIES DATA WATCH MANAGEMENT
# =============================================================================
def get_concentration_change_flag(fiber, flagName, default=False):
    if not hasattr(fiber, flagName):
        return bool(default)

    value = getattr(fiber, flagName)

    try:
        return bool(int(value))
    except Exception:
        return bool(value)


def make_time_series_watch(fiber, fiberType, fiber_spec):
    comp_ids = np.asarray(fiber_spec["record_comp_ids"], dtype=int)

    pointer_getters = OrderedDict([
        ("v",          lambda seg: seg._ref_v),
        ("vext0",      lambda seg: seg._ref_vext[0]),
        ("vext1",      lambda seg: seg._ref_vext[1]),
        ("ik",         lambda seg: seg._ref_ik),
        ("ina",        lambda seg: seg._ref_ina),
        ("ek",         lambda seg: seg._ref_ek),
        ("ena",        lambda seg: seg._ref_ena),
        ("i_cap",      lambda seg: seg._ref_i_cap),
        ("i_membrane", lambda seg: seg._ref_i_membrane),
    ])

    if get_concentration_change_flag(fiber, "changesKi"):
        pointer_getters["ki"] = lambda seg: seg._ref_ki

    if get_concentration_change_flag(fiber, "changesKo"):
        pointer_getters["ko"] = lambda seg: seg._ref_ko

    if get_concentration_change_flag(fiber, "changesNai"):
        pointer_getters["nai"] = lambda seg: seg._ref_nai

    if get_concentration_change_flag(fiber, "changesNao"):
        pointer_getters["nao"] = lambda seg: seg._ref_nao

    watch = OrderedDict(
        (
            variable,
            {"comp_ids": [], "refs": []},
        )
        for variable in pointer_getters
    )

    for comp_id in comp_ids:
        comp_id = int(comp_id)
        sec = nrn_helpers.get_comp_sec(
            fiber=fiber,
            comp_id=comp_id,
            fiberType=fiberType,
        )
        segment = sec(0.5)

        for variable, get_pointer in pointer_getters.items():
            try:
                pointer = get_pointer(segment)
            except (AttributeError, IndexError):
                continue

            watch[variable]["comp_ids"].append(comp_id)
            watch[variable]["refs"].append(pointer)

    return OrderedDict(
        (variable, spec)
        for variable, spec in watch.items()
        if spec["refs"]
    )


# =============================================================================
# RECORDERS
# =============================================================================
def make_sample_times(
    start_ms,
    stop_ms,
    sample_dt,
    stop_guard_ms,
):
    """Create recorder times that finish safely before a checkpoint.

    NEURON fixed-step runs can stop a few floating-point units below the
    requested checkpoint target. A Vector.record(..., tvec) event scheduled
    between the actual h.t and the nominal target remains in the event queue
    and prevents SaveState.save(). The guard keeps the final scheduled record
    event at least stop_guard_ms before the nominal checkpoint target.
    """
    start_ms = float(start_ms)
    stop_ms = float(stop_ms)
    sample_dt = float(sample_dt)
    stop_guard_ms = float(stop_guard_ms)

    if sample_dt <= 0:
        raise ValueError("Sampling interval must be positive.")

    if stop_guard_ms < 0:
        raise ValueError("Recorder stop guard cannot be negative.")

    first_sample_ms = start_ms + sample_dt
    latest_sample_ms = stop_ms - stop_guard_ms

    if first_sample_ms > latest_sample_ms + 1e-12:
        return np.empty(0, dtype=float)

    sample_count = int(np.floor(
        (latest_sample_ms - first_sample_ms + 1e-12) / sample_dt
    )) + 1

    sample_times = (
        first_sample_ms
        + sample_dt * np.arange(sample_count, dtype=float)
    )

    return sample_times[sample_times <= latest_sample_ms + 1e-12]


def make_time_series_recorders(h, watch, start_ms, stop_ms, sample_dt):
    """Create one fixed-rate recorder bank for the whole checkpoint."""
    sample_times = make_sample_times(
        start_ms=start_ms,
        stop_ms=stop_ms,
        sample_dt=sample_dt,
        stop_guard_ms=float(h.dt)
    )

    schedule = h.Vector(sample_times.tolist())

    time_recorder = h.Vector()
    time_recorder.record(h._ref_t, schedule)
    variable_recorders = OrderedDict()

    for variable, spec in watch.items():
        vectors = []

        for pointer in spec["refs"]:
            vector = h.Vector()
            vector.record(pointer, schedule)
            vectors.append(vector)

        variable_recorders[variable] = {
            "comp_ids": spec["comp_ids"],
            "vectors": vectors,
        }

    recorders = {
        "schedule": schedule,
        "time": time_recorder,
        "variables": variable_recorders,
        "base_sample_dt": float(sample_dt),
    }

    # This is called once, before advancing the checkpoint.
    h.frecord_init()
    return recorders


def stop_time_series_recorders(recorders):
    if recorders is None:
        return

    recorders["time"].play_remove()

    for spec in recorders["variables"].values():
        for vector in spec["vectors"]:
            vector.play_remove()
            
    recorders["schedule"] = None
    recorders["time"] = None
    recorders["variables"].clear()



def make_mode_interval(start_ms, mode, logger_enabled, sample_dt):
    return {
        "start_ms": float(start_ms),
        "stop_ms": None,
        "mode": str(mode),
        "logger_enabled": bool(logger_enabled),
        "sample_dt": float(sample_dt),
    }


def close_mode_interval(intervals, stop_ms):
    if intervals:
        intervals[-1]["stop_ms"] = float(stop_ms)


def _select_output_rows(times, intervals, base_sample_dt):
    """Select all dense rows and stride-sampled sparse rows by index."""
    times = np.asarray(times, dtype=float)
    keep = np.zeros(times.size, dtype=bool)
    base_sample_dt = float(base_sample_dt)
    tol = max(1e-9, base_sample_dt * 1e-6)

    if base_sample_dt <= 0:
        raise ValueError("Base sampling interval must be positive.")

    for interval in intervals:
        if not interval["logger_enabled"]:
            continue

        start_ms = float(interval["start_ms"])
        stop_ms = float(interval["stop_ms"])

        interval_indices = np.flatnonzero(
            (times > start_ms + tol)
            & (times <= stop_ms + tol)
        )

        if interval_indices.size == 0:
            continue

        if interval["mode"] == "dense":
            keep[interval_indices] = True
            continue

        sample_dt = float(interval["sample_dt"])
        stride = max(1, int(round(sample_dt / base_sample_dt)))

        first_target_ms = start_ms + sample_dt
        first_position = int(
            np.searchsorted(
                times[interval_indices],
                first_target_ms - tol,
                side="left",
            )
        )

        if first_position >= interval_indices.size:
            continue

        sparse_indices = interval_indices[first_position::stride]
        keep[sparse_indices] = True

    return keep


# =============================================================================
# WRITE DATA TO CSV
# =============================================================================
def read_last_csv_row(file_path):
    file_path = Path(file_path)

    with file_path.open("rb") as file:
        file.seek(0, 2)
        position = file.tell() - 1

        while position >= 0:
            file.seek(position)
            if file.read(1) not in (b"\n", b"\r"):
                break
            position -= 1

        if position < 0:
            return None

        while position > 0:
            position -= 1
            file.seek(position)
            if file.read(1) == b"\n":
                position += 1
                break

        file.seek(position)
        line = file.readline().decode("utf-8")

    return next(csv.reader([line]))


def append_variable_rows(file_path, times, comp_ids, values):
    file_path = Path(file_path)
    times = np.asarray(times, dtype=float)
    comp_ids = np.asarray(comp_ids, dtype=int)
    values = np.asarray(values, dtype=float)

    if values.shape != (times.size, comp_ids.size):
        raise ValueError(
            f"Data shape {values.shape} does not match "
            f"({times.size}, {comp_ids.size})."
        )

    if times.size == 0:
        return

    if np.any(np.diff(times) <= 0):
        raise ValueError("Time-series chunk times must be strictly increasing.")

    header = [
        "time_ms",
        *(f"comp_{int(comp_id)}" for comp_id in comp_ids),
    ]

    with file_path.open("r", newline="", encoding="utf-8") as file:
        stored_header = next(csv.reader(file), None)

    if stored_header != header:
        raise ValueError(
            f"Columns in {file_path} do not match the current recorder."
        )

    last_row = read_last_csv_row(file_path)

    if last_row is not None and last_row != header:
        last_saved_time = float(last_row[0])

        if times[0] < last_saved_time - 1e-9:
            raise ValueError(
                f"New data for {file_path} begins at {times[0]} ms, "
                f"before the existing final time {last_saved_time} ms."
            )

        keep = times > last_saved_time + 1e-9
        times = times[keep]
        values = values[keep, :]

    if times.size == 0:
        return

    with file_path.open("a", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)

        for time_ms, value_row in zip(times, values):
            writer.writerow([
                float(time_ms),
                *(float(value) for value in value_row),
            ])

        file.flush()
        os.fsync(file.fileno())


def write_time_series_recorder_data(checkpoint_dir, recorders, intervals):
    if recorders is None:
        return

    times = nrn_helpers.convert_nrn_vec_to_numpy_array(recorders["time"])
    keep = _select_output_rows(
        times=times,
        intervals=intervals,
        base_sample_dt=recorders["base_sample_dt"],
    )
    selected_times = times[keep]

    for variable, spec in recorders["variables"].items():
        values = np.column_stack([
            nrn_helpers.convert_nrn_vec_to_numpy_array(vector)
            for vector in spec["vectors"]
        ])

        append_variable_rows(
            file_path=(
                Path(checkpoint_dir)
                / "time_series"
                / f"time_series_{variable}.csv.tmp"
            ),
            times=selected_times,
            comp_ids=spec["comp_ids"],
            values=values[keep, :],
        )

# =============================================================================
# TEMPORARY / FINAL CSV FILES
# =============================================================================
def prepare_time_series_tmp_files(checkpoint_dir, watch):
    checkpoint_dir = Path(checkpoint_dir)
    time_series_dir = checkpoint_dir / "time_series"
    time_series_dir.mkdir(parents=True, exist_ok=True)
    

    for variable, spec in watch.items():
        file_path = (time_series_dir / f"time_series_{variable}.csv.tmp").resolve()
        header = [
            "time_ms",
            *(f"comp_{int(comp_id)}" for comp_id in spec["comp_ids"]),
        ]

        with file_path.open("w", newline="", encoding="utf-8") as file:
            csv.writer(file).writerow(header)


def finalize_time_series_files(checkpoint_dir, watch):
    checkpoint_dir = Path(checkpoint_dir)

    for variable in watch:
        tmp_path = checkpoint_dir / "time_series" / f"time_series_{variable}.csv.tmp"
        final_path = checkpoint_dir / "time_series" / f"time_series_{variable}.csv"
        tmp_path.replace(final_path)

