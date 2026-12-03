# -*- coding: utf-8 -*-

# =============================================================================
# STANDARD IMPORTS
# =============================================================================
import datetime
import sys
import traceback
import json

import multiprocessing as mp
import numpy as np

from pathlib import Path
from itertools import product

# =============================================================================
# CUSTOM IMPORTS
# =============================================================================

from simulations import run_job, expand_simulation_parameter_sweeps
from geometry import save_geometry_if_missing
import checkpoints as chkpts
import terminal_logging


# =============================================================================
# MAIN FUNCTION
# =============================================================================

def main():
    
    # run_name = "test run"
    run_name = "biphasic_ads_runs"
    
    #--------------------------------------------------------------------------
    # SET UP FILE PATHS
    #--------------------------------------------------------------------------
    model_root = Path(__file__).resolve().parent
    
    neuron_root = model_root / "neuronFiles"
    
    project_root = model_root.parent
    
    allruns_root = project_root / "runs"
    
    run_dir, config_dir = (get_existing_run_and_config_dir(allruns_root, 
                                                                 run_name))
    
    jobs_dir, geom_dir = get_jobs_and_geom_dir(run_dir)
    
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
            # EXTRACT AND SAVE FIBER GEOMETRY
            #------------------------------------------------------------------
            # This is mostly for use outside of Python and is helpful for
            # determining logging compartments and plotting, etc.
            save_geometry_if_missing(
                neuron_root=neuron_root,
                output_dir=geom_dir
            )
            
            #------------------------------------------------------------------
            # DETERMINE SIMULATIONS TO RUN FROM JSON FILE
            #------------------------------------------------------------------    
            simulations = (load_config_list(config_dir 
                                                  / "simulations.json"))
            
            enabled_simulations = [
                simulation
                for simulation in simulations
                if simulation.get("enabled", False)
            ]
            
            expanded_simulations = expand_simulation_parameter_sweeps(
                simulations=enabled_simulations,
            )
            
            #------------------------------------------------------------------
            # DETERMINE FIBERS TO USE FROM JSON FILE
            #------------------------------------------------------------------
            fibers = load_config_list(config_dir / "fibers.json")
            
            
            #------------------------------------------------------------------
            # PREPARE JOBS TO RUN
            #------------------------------------------------------------------
            jobs = build_jobs(
                simulations=expanded_simulations,
                fibers=fibers,
                neuron_root=neuron_root,
                run_dir=run_dir,
            )
            
            pending_jobs = []

            for job in jobs:
                if is_job_complete(job):
                    continue
            
                chkpts.add_restart_info(job)
                pending_jobs.append(job)
            
            
            
            #------------------------------------------------------------------
            # RUN PARALLEL JOBS
            #------------------------------------------------------------------
            context = mp.get_context("spawn")
        
            if pending_jobs:
                with context.Pool(
                    processes=min(8, len(pending_jobs)),
                    maxtasksperchild=1,
                ) as pool:
                    results = pool.map(run_job, pending_jobs)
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
# DIRECTORY MANAGEMENT & CONFIGURATION
# =============================================================================

def get_existing_run_and_config_dir(runs_root: Path, run_name: str) -> Path:
    run_dir = (runs_root / run_name).resolve()

    if not run_dir.is_dir():
        raise FileNotFoundError(
            f"Run directory does not exist: {run_dir}"
        )
        
    config_dir = (run_dir / "config").resolve()

    if not config_dir.is_dir():
        raise FileNotFoundError(
            f"Run config directory does not exist: {config_dir}"
        )

    return run_dir, config_dir

    
def get_jobs_and_geom_dir(run_dir: Path) -> Path:
    jobs_dir = (run_dir / "jobs").resolve()
    geom_dir = (run_dir / "geometry").resolve()

    jobs_dir.mkdir(parents=True, exist_ok=True)
            
    geom_dir.mkdir(parents=True, exist_ok=True)

    return jobs_dir, geom_dir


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
# JOB MANAGEMENT
# =============================================================================
def build_jobs(
    simulations: list[dict],
    fibers: list[dict],
    neuron_root: str,
    run_dir: Path,
) -> list[dict]:
    jobs = []

    for job_index, (simulation, fiber) in enumerate(
        product(simulations, fibers),
        start=1,
    ):
        job_name = (
            f"{simulation['name']}_"
            f"{fiber['name']}"
        )

        output_dir = run_dir / "jobs" / job_name
        output_dir.mkdir(parents=True, exist_ok=True)

        jobs.append(
            {
                "job_name": job_name,
                "job_id": job_index,
                "simulation": simulation,
                "fiber": fiber,
                "neuron_root": neuron_root,
                "output_dir": str(output_dir),
                "continue_from_checkpoint": False,
                "restart_checkpoint_dir": None,
                "restart_checkpoint_number": None,
                "restart_time_ms": None,
                "restart_state_file": None
            }
        )

    return jobs


def is_job_complete(job: dict) -> bool:
    output_dir = Path(job["output_dir"])
    return (output_dir / "COMPLETE").is_file()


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




