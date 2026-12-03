# -*- coding: utf-8 -*-

# =============================================================================
# STANDARD IMPORTS
# =============================================================================
import csv
import math
import re
import shutil
import datetime

import numpy as np

from pathlib import Path
from collections import OrderedDict

# =============================================================================
# CUSTOM IMPORTS
# =============================================================================
import nrn_helpers

# =============================================================================
# CHECKPOINT RESTORE
# =============================================================================
def add_restart_info(job):
    checkpoints_dir = (Path(job["output_dir"]) / "checkpoints").resolve()

    if not checkpoints_dir.exists():
        return job

    restart_checkpoint_dir = find_last_complete_checkpoint(checkpoints_dir)

    if restart_checkpoint_dir is None:
        return job

    restart_checkpoint_number = parse_number_from_checkpoint_folder(
        restart_checkpoint_dir
    )

    if restart_checkpoint_number is None:
        raise ValueError(
            f"Could not parse checkpoint number from "
            f"{restart_checkpoint_dir.name}"
        )

    state_file = find_nrn_state_file_at_checkpoint(restart_checkpoint_dir)
    restart_time_ms = parse_time_from_checkpoint_state_file(state_file)

    if restart_time_ms is None:
        raise ValueError(
            f"Could not parse checkpoint time from {state_file.name}"
        )

    job["continue_from_checkpoint"] = True
    job["restart_checkpoint_dir"] = restart_checkpoint_dir
    job["restart_checkpoint_number"] = restart_checkpoint_number
    job["restart_time_ms"] = restart_time_ms
    job["restart_state_file"] = state_file

    return job


def find_last_complete_checkpoint(checkpoints_dir):
    checkpoints_dir = Path(checkpoints_dir).resolve()

    if not checkpoints_dir.exists():
        return None

    complete_dirs = [
        path
        for path in checkpoints_dir.glob("checkpoint_*")
        if path.is_dir() and (path / "COMPLETE").exists()
    ]

    if not complete_dirs:
        return None

    complete_dirs.sort()
    return complete_dirs[-1]


def parse_number_from_checkpoint_folder(checkpoint_dir):
    match = re.fullmatch(r"checkpoint_(\d+)", Path(checkpoint_dir).name)
    return None if match is None else int(match.group(1))


def find_nrn_state_file_at_checkpoint(checkpoint_dir):
    checkpoint_dir = Path(checkpoint_dir).resolve()
    state_files = sorted(checkpoint_dir.glob("state_t*.sav"))

    if len(state_files) == 0:
        raise FileNotFoundError(
            f"No state_t*.sav file found in {checkpoint_dir}"
        )

    if len(state_files) > 1:
        raise RuntimeError(
            f"Multiple state_t*.sav files found in {checkpoint_dir}. "
            "Expected exactly one."
        )

    return state_files[0]


def parse_time_from_checkpoint_state_file(state_file):
    match = re.fullmatch(
        r"state_t(-?\d+(?:\.\d+)?)ms\.sav",
        Path(state_file).name,
    )
    return None if match is None else float(match.group(1))


# =============================================================================
# CHECKPOINT TARGETS / DIRECTORIES
# =============================================================================
def get_checkpoint_period(simulation):
    checkpoint_settings = simulation["save_settings"]["checkpoints"]
    
    if bool(checkpoint_settings["sync_to_pulse_period"]):
        pulse_settings = simulation["stimulation"]["injected_pulses"]
        period = float(pulse_settings["pulse_period_ms"])
    else:
        period = float(checkpoint_settings["checkpoint_period_ms"])

    if period <= 0:
        raise ValueError("Checkpoint period must be positive.")

    return period


def make_checkpoint_targets(
    start_ms,
    stop_ms,
    start_checkpoint_number,
    simulation,
    time_tol_ms,
):
    start_ms = float(start_ms)
    stop_ms = float(stop_ms)
    start_checkpoint_number = int(start_checkpoint_number)
    time_tol_ms = float(time_tol_ms)

    if stop_ms <= start_ms + time_tol_ms:
        return []

    checkpoint_settings = simulation["save_settings"]["checkpoints"]

    if not checkpoint_settings.get("enabled", False):
        return [stop_ms]

    period = float(get_checkpoint_period(simulation))

    if period <= 0.0:
        raise ValueError(
            f"Checkpoint period must be positive; received {period} ms."
        )

    # Derive every periodic target from its absolute checkpoint number.
    # Do not derive the next boundary from h.t, because restored or completed
    # times can differ slightly from the nominal boundary through floating-
    # point integration error. Checkpoint 0 is the initial state at t=0, so
    # checkpoint N has the nominal target N * period.
    next_checkpoint_number = start_checkpoint_number + 1
    targets = []

    while True:
        target_ms = float(next_checkpoint_number * period)

        # stop_ms is appended explicitly below. Avoid adding a periodic target
        # that is effectively identical to, or later than, the final stop.
        if target_ms >= stop_ms - time_tol_ms:
            break

        # A consistency check catches mismatched checkpoint numbering rather
        # than silently constructing a target at or behind the restored time.
        if target_ms <= start_ms + time_tol_ms:
            raise RuntimeError(
                f"Checkpoint {next_checkpoint_number} has nominal target "
                f"{target_ms} ms, which is not after the current time "
                f"{start_ms} ms. Checkpoint numbering and restart metadata "
                "are inconsistent."
            )

        targets.append(target_ms)
        next_checkpoint_number += 1

    targets.append(stop_ms)
    return targets


def prepare_checkpoint_dir(checkpoints_dir, checkpoint_number):
    checkpoint_dir = (
        Path(checkpoints_dir) / f"checkpoint_{int(checkpoint_number):06d}"
    )

    if checkpoint_dir.exists():
        if (checkpoint_dir / "COMPLETE").exists():
            raise FileExistsError(
                f"Complete checkpoint already exists: {checkpoint_dir}"
            )
        shutil.rmtree(checkpoint_dir)

    checkpoint_dir.mkdir(parents=True)
    return checkpoint_dir


# =============================================================================
# CHECKPOINT SAVE
# =============================================================================
def save_checkpoint(h, checkpoint_dir, watch):
    checkpoint_dir = Path(checkpoint_dir)
    checkpoint_dir.mkdir(parents=True, exist_ok=True)

    time_ms = float(h.t)
    time_text = f"{time_ms:.6f}"
    state_path = checkpoint_dir / f"state_t{time_text}ms.sav"
    state_tmp = checkpoint_dir / f"state_t{time_text}ms.sav.tmp"

    save_state = h.SaveState()
    save_state.save()
    save_state.fwrite(h.File(state_tmp.as_posix()))
    state_tmp.replace(state_path)

    if watch is None:
        return

    snapshot_dir = checkpoint_dir / "snapshot"
    snapshot_dir.mkdir(parents=True, exist_ok=True)

    comp_ids = [int(comp_id) for comp_id in watch["comp_ids"]]
    header = ["time_ms", *(f"comp_{comp_id}" for comp_id in comp_ids)]

    for variable, spec in watch["variables"].items():
        snapshot_path = snapshot_dir / f"{variable}.csv"
        snapshot_tmp = snapshot_dir / f"{variable}.csv.tmp"
        values = [
            float(spec["getter"](segment))
            for segment in spec["segments"]
        ]

        with snapshot_tmp.open("w", newline="", encoding="utf-8") as file:
            writer = csv.writer(file)
            writer.writerow(header)
            writer.writerow([time_ms, *values])

        snapshot_tmp.replace(snapshot_path)


def mark_checkpoint_complete(checkpoint_dir, job_id, time_ms, checkpoint_number):
    checkpoint_dir = Path(checkpoint_dir)
    complete_tmp = checkpoint_dir / "COMPLETE.tmp"
    complete_path = checkpoint_dir / "COMPLETE"
    complete_tmp.write_text("complete\n", encoding="utf-8")
    complete_tmp.replace(complete_path)
    
    print(
        f"Worker {job_id} completed checkpoint {checkpoint_number} "
        f"for {time_ms} ms at {datetime.datetime.now()}."
    )


# =============================================================================
# CHECKPOINT WATCH MANAGEMENT
# =============================================================================
def make_checkpoint_watch(fiber, fiberType):
    comp_ids = np.arange(int(fiber.N_comps), dtype=int)

    segments = [
        nrn_helpers.get_comp_sec(
            fiber=fiber,
            comp_id=int(comp_id),
            fiberType=fiberType,
        )(0.5)
        for comp_id in comp_ids
    ]

    variable_getters = OrderedDict([
        ("v",          lambda seg: seg.v),
        ("vext0",      lambda seg: seg.vext[0]),
        ("vext1",      lambda seg: seg.vext[1]),
        ("ik",         lambda seg: seg.ik),
        ("ina",        lambda seg: seg.ina),
        ("ek",         lambda seg: seg.ek),
        ("ena",        lambda seg: seg.ena),
        ("i_cap",      lambda seg: seg.i_cap),
        ("i_membrane", lambda seg: seg.i_membrane),
        ("ki",         lambda seg: seg.ki),
        ("ko",         lambda seg: seg.ko),
        ("nai",        lambda seg: seg.nai),
        ("nao",        lambda seg: seg.nao),
    ])

    variables = OrderedDict()

    for variable, getter in variable_getters.items():
        try:
            for segment in segments:
                getter(segment)
        except (AttributeError, IndexError):
            continue

        variables[variable] = {
            "getter": getter,
            "segments": segments,
        }

    return {
        "comp_ids": comp_ids,
        "variables": variables,
    }
