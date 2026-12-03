# -*- coding: utf-8 -*-

# =============================================================================
# STANDARD IMPORTS
# =============================================================================
import datetime
import sys
import traceback
import json
import csv

import multiprocessing as mp
import numpy as np

from pathlib import Path
from itertools import product


# =============================================================================
# CUSTOM IMPORTS
# =============================================================================
import nrn_helpers
import stimulation
import terminal_logging


# =============================================================================
# MAIN FUNCTION
# =============================================================================
def main():
    
    run_name = "single_APs"
    
    #--------------------------------------------------------------------------
    # SET UP FILE PATHS
    #--------------------------------------------------------------------------
    model_root = Path(__file__).resolve().parent
    
    neuron_root = model_root / "neuronFiles"
    
    project_root = model_root.parent
    
    allruns_root = project_root / "runs"
    
    run_dir = (get_existing_run_dir(allruns_root, run_name))
    
    log_file = terminal_logging.get_log_filename(run_dir)
    
    #--------------------------------------------------------------------------
    # OUTPUT LOG SET UP
    #--------------------------------------------------------------------------
    programStartTime = datetime.datetime.now()
    
    with terminal_logging.TeeOutput(log_file):
        try:
            print(f"Python script started at {programStartTime}.\n")
            print(f"Experiment directory: {run_dir}")
            print(f"Terminal log file: {log_file}")
            
            #------------------------------------------------------------------
            # DETERMINE FIBERS TO USE FROM JSON FILE
            #------------------------------------------------------------------
            fibers = load_config_list(run_dir / "fibers.json")
            
            
            #------------------------------------------------------------------
            # PREPARE JOBS TO RUN
            #------------------------------------------------------------------
            jobs = build_jobs(
                fibers=fibers,
                neuron_root=neuron_root,
                run_dir=run_dir,
            )
            
            #------------------------------------------------------------------
            # RUN PARALLEL JOBS
            #------------------------------------------------------------------
            context = mp.get_context("spawn")
        
            if jobs:
                with context.Pool(
                    processes=min(5, len(jobs)),
                    maxtasksperchild=1,
                ) as pool:
                    results = pool.map(run_job, jobs)
            else:
                results = []
                print("All jobs are already complete.")
                
                
                
            programEndTime = datetime.datetime.now()
            print(f"Python script ended at {programEndTime}.\n")
    
        except Exception:
            print("\nPython script failed. Traceback:", file=sys.stderr)
            traceback.print_exc()
            raise
    
    
# =============================================================================
# SINGLE AP JOBS
# =============================================================================

def build_jobs(
    fibers: list[dict],
    neuron_root: str,
    run_dir: Path,
) -> list[dict]:
    jobs = []

    for job_index, fiber in enumerate(
        fibers,
        start=1,
    ):
        job_name = (
            f"{fiber['name']}"
        )

        output_dir = run_dir / "jobs" / job_name
        output_dir.mkdir(parents=True, exist_ok=True)

        jobs.append(
            {
                "job_name": job_name,
                "job_id": job_index,
                "fiber": fiber,
                "neuron_root": neuron_root,
                "output_dir": str(output_dir),
            }
        )

    return jobs
   
def run_job(job):
    job_id = job["job_id"]
    fiber_spec = job["fiber"]
    neuron_root = Path(job["neuron_root"])
    output_dir = Path(job["output_dir"])


    fiber_name = fiber_spec["name"]

    print(
        f"Worker {job_id} started a simulation on "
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

    # ------------------------------------------------------------------
    # SET TIMING OPTIONS
    # ------------------------------------------------------------------
    tstop_ms = 100.0
    dt_ms = float(0.001)
    h.dt = dt_ms
    h.steps_per_ms = 1.0 / dt_ms

    # Keep CVode and stdrun.hoc's using_cvode_ flag synchronized.
    h.cvode_active(0)

    # ------------------------------------------------------------------
    # ADD STIMULATION
    # ------------------------------------------------------------------

    try:
        inj_amp = fiber_spec["injectedStimOpts"]["amp_nA"]
    except (KeyError, TypeError) as exc:
        raise ValueError(
            f"Worker {job_id}: get_inj_amp_from_fiber is enabled, but "
            "fiber_spec must contain fiber_spec['injectedStimOpts']"
            "['amp_nA']."
        ) from exc


    inj_width = 0.5

    inj_delay = 2.0

    inj_period = 1e8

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

    # ------------------------------------------------------------------
    # SETUP DATA RECORDERS
    # ------------------------------------------------------------------
    recorders = build_recorders(h=h, fiber=fiber, fiber_spec=fiber_spec)

    # ------------------------------------------------------------------
    # RUN SIMULAITON
    # ------------------------------------------------------------------
    h.run(tstop_ms)
    
    # ------------------------------------------------------------------
    # SAVE OUTPUT
    # ------------------------------------------------------------------
    results = recordings_to_numpy(recorders=recorders)
    
    output_files = save_recordings_csv(recorders=recorders, 
                                       output_dir=output_dir,
                                       fiber_name=fiber_name)


    # ------------------------------------------------------------------
    # COMPLETE
    # ------------------------------------------------------------------
    complete_file = output_dir / "COMPLETE"
    complete_file.write_text("complete\n", encoding="utf-8")

    print(
        f"Worker {job_id} completed simulation on "
        f"the {fiber_name} fiber at {datetime.datetime.now()}."
    )

    return {
        "job_id": job_id,
        "status": "complete",
    }
    

# =============================================================================
# DIRECTORY MANAGEMENT & CONFIGURATION
# =============================================================================

def get_existing_run_dir(runs_root: Path, run_name: str) -> Path:
    run_dir = (runs_root / run_name).resolve()

    if not run_dir.is_dir():
        raise FileNotFoundError(
            f"Run directory does not exist: {run_dir}"
        )

    return run_dir

def load_config_list(path: Path | str) -> list[dict]:
    path = Path(path).resolve()

    if not path.is_file():
        raise FileNotFoundError(f"Configuration file not found: {path}")

    with path.open("r", encoding="utf-8") as file:
        data = json.load(file)

    if not isinstance(data, list):
        raise TypeError(f"Expected a JSON list in {path}")

    return data

# =============================================================================
# DATA RECORDERS
# =============================================================================
def build_recorders(h, fiber, fiber_spec):
    """
    Build ordinary Vector.record() recorders for one fiber.

    Parameters
    ----------
    fiber
        Built NEURON fiber/template instance.

    fiber_spec : dict
        One fiber entry from fibers.json. Expected to contain:
            record_comp_ids
            recording_refs

    Returns
    -------
    recorders : dict
        {
            "time_ms": h.Vector,
            "by_comp": {
                comp_id: {
                    recording_name: h.Vector,
                    ...
                },
                ...
            },
            "skipped": [
                {
                    "comp_id": ...,
                    "name": ...,
                    "source": ...,
                    "mechanism": ...,
                    "variable": ...
                },
                ...
            ]
        }

    A recording is skipped only when its requested mechanism or
    segment-level reference does not exist in that compartment.
    """
    record_comp_ids = fiber_spec.get("record_comp_ids", [])
    recording_refs = fiber_spec.get("recording_refs", [])

    if not record_comp_ids:
        raise ValueError(
            f'Fiber "{fiber_spec.get("name")}" has no record_comp_ids.'
        )

    if not recording_refs:
        raise ValueError(
            f'Fiber "{fiber_spec.get("name")}" has no recording_refs.'
        )

    validate_recording_refs(recording_refs)

    recorders = {
        "time_ms": make_vector_recorder(h=h, ptr=h._ref_t),
        "by_comp": {},
        "skipped": [],
    }

    for comp_id in record_comp_ids:
        comp_id = int(comp_id)
        sec = nrn_helpers.get_comp_sec(fiber=fiber, 
                                       comp_id=comp_id, 
                                       fiberType=fiber_spec["fiberType"])
        seg = sec(0.5)

        comp_recorders = {}

        for ref_spec in recording_refs:
            ptr = resolve_recording_ref(
                seg=seg,
                ref_spec=ref_spec,
            )

            if ptr is None:
                skipped = {
                    "comp_id": comp_id,
                    "name": ref_spec["name"],
                    "source": ref_spec["source"],
                    "variable": ref_spec["variable"],
                }

                if ref_spec["source"] == "mechanism":
                    skipped["mechanism"] = ref_spec["mechanism"]

                recorders["skipped"].append(skipped)
                continue

            comp_recorders[ref_spec["name"]] = (
                make_vector_recorder(h=h, ptr=ptr)
            )

        recorders["by_comp"][comp_id] = comp_recorders

    return recorders

def validate_recording_refs(recording_refs):
    """
    Validate the structure of the recording_refs list before recorders
    are created.
    """
    seen_names = set()

    for i, ref_spec in enumerate(recording_refs):
        for field in ("name", "source", "variable"):
            if field not in ref_spec:
                raise KeyError(
                    f"recording_refs[{i}] is missing required field "
                    f'"{field}".'
                )

        name = ref_spec["name"]
        source = ref_spec["source"]

        if name in seen_names:
            raise ValueError(
                f'Duplicate recording name "{name}" in recording_refs.'
            )
        seen_names.add(name)

        if source not in ("segment", "mechanism"):
            raise ValueError(
                f'Invalid source "{source}" for recording "{name}".'
            )

        if source == "mechanism" and "mechanism" not in ref_spec:
            raise KeyError(
                f'Mechanism recording "{name}" is missing the '
                f'"mechanism" field.'
            )


def resolve_recording_ref(seg, ref_spec):
    """
    Resolve one fibers.json recording_refs entry for one segment.

    Returns
    -------
    ptr
        NEURON pointer to record, or None if the requested mechanism
        or segment-level variable is not present in this compartment.

    Notes
    -----
    Missing mechanisms are normal because not every compartment contains
    every mechanism listed for a fiber.

    If a mechanism IS present but the requested variable is not exposed
    as a NEURON reference, an AttributeError is raised. That usually
    indicates a bad variable name or a MOD variable that still needs
    to be exposed (for example, with RANGE).
    """
    source = ref_spec["source"]
    variable = ref_spec["variable"]
    ref_attr = f"_ref_{variable}"

    if source == "segment":
        if not hasattr(seg, ref_attr):
            return None

        return getattr(seg, ref_attr)

    if source == "mechanism":
        mech_name = ref_spec["mechanism"]

        if not hasattr(seg, mech_name):
            return None

        mech = getattr(seg, mech_name)

        if not hasattr(mech, ref_attr):
            raise AttributeError(
                f'Mechanism "{mech_name}" is present in segment '
                f'{seg}, but it does not expose "{ref_attr}". '
                f'Check recording_refs in fibers.json and the MOD file.'
            )

        return getattr(mech, ref_attr)

    raise ValueError(
        f'Unknown recording source "{source}" for '
        f'recording "{ref_spec.get("name", "<unnamed>")}". '
        f'Expected "segment" or "mechanism".'
    )

def make_vector_recorder(h, ptr):
    """
    Create a NEURON Vector that records ptr every integration step.
    """
    vec = h.Vector()
    vec.record(ptr)
    return vec

def recordings_to_numpy(recorders):
    """
    Copy completed NEURON Vector recordings into ordinary NumPy arrays.

    Call this AFTER the simulation has finished.
    """
    output = {
        "time_ms": recorders["time_ms"].as_numpy().copy(),
        "by_comp": {},
    }

    for comp_id, comp_recorders in recorders["by_comp"].items():
        output["by_comp"][comp_id] = {
            name: vec.as_numpy().copy()
            for name, vec in comp_recorders.items()
        }

    return output

def save_recordings_csv(
    recorders,
    output_dir,
    fiber_name,
):
    """
    Save one CSV file per recorded compartment.

    Each CSV contains:
        time_ms, <recorded variable 1>, <recorded variable 2>, ...

    Only variables for which a recorder was actually attached to that
    compartment are included. Skipped references are not written.

    Parameters
    ----------
    recorders : dict
        Recorder structure returned by build_recorders().

    output_dir : str or Path
        Directory where the CSV files will be written.

    fiber_name : str
        Name used in each output filename.

    Returns
    -------
    output_files : dict
        Mapping from comp_id to the Path of the CSV written for that
        compartment.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    results = recordings_to_numpy(recorders)
    time_ms = results["time_ms"]

    output_files = {}

    for comp_id, comp_data in results["by_comp"].items():
        if not comp_data:
            continue

        variable_names = list(comp_data.keys())

        for name in variable_names:
            if len(comp_data[name]) != len(time_ms):
                raise ValueError(
                    f'Recording "{name}" for comp_id {comp_id} has '
                    f"{len(comp_data[name])} samples, but time_ms has "
                    f"{len(time_ms)} samples."
                )

        output_file = (
            output_dir
            / f"{fiber_name}_comp_{comp_id}.csv"
        )

        with output_file.open(
            "w",
            newline="",
            encoding="utf-8",
        ) as f:
            writer = csv.writer(f)

            writer.writerow(
                ["time_ms", *variable_names]
            )

            for row_idx in range(len(time_ms)):
                writer.writerow(
                    [
                        time_ms[row_idx],
                        *[
                            comp_data[name][row_idx]
                            for name in variable_names
                        ],
                    ]
                )

        output_files[comp_id] = output_file

    return output_files


# =============================================================================
# MAIN GUARDED RUN
# =============================================================================
# This guard is important when using spawn multiprocessing so that each worker
#   doesn't try to create more workers.
if __name__ == "__main__":
    
    # This freeze_support() is important if packaging into a 
    #   .exe later on, but not essential here. 
    #   It's harmless to leave in though.
    mp.freeze_support()
    
    main()