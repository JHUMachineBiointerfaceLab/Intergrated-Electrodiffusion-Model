# -*- coding: utf-8 -*-
"""
checkpoint.py

Checkpoint/state saving and sparse/dense chunk logging helpers for the NEURON
model-comparison scripts.

Current recorder design:
    - Checkpointed runs do not use Vector.record() and do not call h.frecord_init().
    - Each checkpoint builds explicit sample-time schedules.
    - The simulation advances to each requested sample time with h.continuerun(t).
    - Values are read directly from HOC pointer references into NumPy arrays.
    - Dense/sparse split output is written directly from those manual sample bundles.
    - NEURON-readable SaveState files and one-row snapshot CSVs are saved.

This avoids the two failure modes seen with Vector.record-based checkpointing:
    - native crashes at repeated h.frecord_init() calls, and
    - empty chunk CSVs after active recorder vectors stopped collecting samples.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
import csv
import json
import os
import re
import shutil

import numpy as np
from neuron import h

import utils


# =============================================================================
# LOGGER CONFIG
# =============================================================================

@dataclass
class VariableLoggerConfig:
    sparseSampleDt: float = 0.1
    denseSampleDt: float = 0.005

    # Event-centered dense logging.
    denseBeforeMs: float = 0.05
    denseAfterMs: float = 2.0
    denseEventTimes: list[float] = field(default_factory=list)

    # Phase-within-checkpoint dense logging.
    # If set, samples in [chunkStartMs, chunkStartMs + densePhaseDurationMs]
    # are treated as dense.
    densePhaseDurationMs: float | None = None

    # If True, write separate dense and sparse CSVs per checkpoint:
    #   chunk_dense_...csv
    #   chunk_sparse_...csv
    splitDenseSparseChunks: bool = False

    # If True, the dense/sparse boundary time is included in both split files.
    includeDenseSparseBoundary: bool = True

    # Threshold-triggered dense logging.
    # In manual-sampling mixed mode, this records the checkpoint internally at
    # denseSampleDt, detects threshold crossings, then writes sparse rows except
    # inside dense windows around detected events.
    thresholdEnabled: bool = False
    thresholdValue: float = -20.0
    thresholdDirection: str = "up"   # "up", "down", or "either"
    thresholdColumnSubstring: str = "_Vm_mV"

    toleranceMs: float = 1e-9


# =============================================================================
# TIME TOLERANCE HELPERS
# =============================================================================

def getTimeToleranceMs(loggerConfig=None):
    """
    Practical tolerance for NEURON fixed-step floating-point time drift.

    This is intentionally larger than VariableLoggerConfig.toleranceMs because
    h.t can drift by ~1e-6 ms over long runs and after SaveState restore.
    The tolerance is used only to decide whether a requested time is
    meaningfully different from NEURON's current h.t.
    """

    baseTolMs = 1e-4

    try:
        dtTolMs = 10.0 * abs(float(h.dt))
    except Exception:
        dtTolMs = 0.0

    if loggerConfig is None:
        configTolMs = 0.0
    else:
        configTolMs = 100.0 * abs(float(getattr(loggerConfig, "toleranceMs", 1e-9)))

    return max(baseTolMs, dtTolMs, configTolMs)


def timesCloseMs(a, b, loggerConfig=None):
    return abs(float(a) - float(b)) <= getTimeToleranceMs(loggerConfig)


def timeIsMeaningfullyBeforeMs(a, b, loggerConfig=None):
    """
    Return True when a is before b by more than the time-drift tolerance.
    """

    return float(a) < float(b) - getTimeToleranceMs(loggerConfig)


def timeIsMeaningfullyAfterMs(a, b, loggerConfig=None):
    """
    Return True when a is after b by more than the time-drift tolerance.
    """

    return float(a) > float(b) + getTimeToleranceMs(loggerConfig)


def snapTimeToGridMs(timeMs, gridMs=None, loggerConfig=None):
    """
    Snap a time to a nearby grid value only when it is already within drift
    tolerance. This keeps planned checkpoint boundaries clean without hiding
    meaningful timing differences.
    """

    timeMs = float(timeMs)

    if gridMs is None:
        return timeMs

    gridMs = float(gridMs)

    if gridMs <= 0:
        return timeMs

    nearest = round(timeMs / gridMs) * gridMs

    if timesCloseMs(timeMs, nearest, loggerConfig):
        return float(round(nearest, 12))

    return timeMs


# =============================================================================
# ATOMIC FILE WRITING HELPERS
# =============================================================================

def atomicPath(path: Path) -> Path:
    return Path(path).with_name(Path(path).name + ".tmp")


def atomicReplace(tmpPath: Path, finalPath: Path):
    os.replace(tmpPath, finalPath)


def writeJsonAtomic(path: Path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = atomicPath(path)

    with open(tmp, "w", encoding="utf-8") as fp:
        json.dump(obj, fp, indent=2)
        fp.flush()
        os.fsync(fp.fileno())

    atomicReplace(tmp, path)


def writeTextAtomic(path: Path, text: str):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = atomicPath(path)

    with open(tmp, "w", encoding="utf-8") as fp:
        fp.write(text)
        fp.flush()
        os.fsync(fp.fileno())

    atomicReplace(tmp, path)


# =============================================================================
# NEURON SAVE / RESTORE
# =============================================================================

def saveNeuronStateAtomic(path: Path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = atomicPath(path)

    saveState = h.SaveState()
    saveState.save()

    fileObj = h.File()
    fileObj.wopen(str(tmp))
    saveState.fwrite(fileObj)
    fileObj.close()

    atomicReplace(tmp, path)


def restoreNeuronState(path: Path):
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(f"NEURON SaveState file does not exist: {path}")

    saveState = h.SaveState()

    fileObj = h.File()
    fileObj.ropen(str(path))
    saveState.fread(fileObj)
    fileObj.close()

    saveState.restore()

    return saveState


# =============================================================================
# WATCHED VARIABLES
# =============================================================================

def addIfRefExists(specs, label, obj, refName):
    if hasattr(obj, refName):
        specs.append((label, getattr(obj, refName)))


def getFiberChangeFlag(fiber, flagName, default=False):
    """
    Read scalar model-level change flags exposed by the HOC template.

    Expected HOC fields:
        changesNai
        changesNao
        changesKi
        changesKo
    """

    if not hasattr(fiber, flagName):
        return bool(default)

    value = getattr(fiber, flagName)

    try:
        return bool(int(value))
    except Exception:
        return bool(value)


def makeWatchSpecs(fiberRecords, monitorConfig):
    """
    Define variables to sample during each checkpoint chunk.

    monitorConfig format:
        {
            instanceLabel: [compId0, compId1, ...],
            ...
        }

    Vm is always sampled. Ion concentrations are sampled only if the fiber
    exposes the matching HOC change flag:
        changesNai, changesNao, changesKi, changesKo

    Calcium is intentionally not recorded.
    """

    specs = []

    recordByLabel = {
        record.instanceLabel: record
        for record in fiberRecords
    }

    for instanceLabel, compIds in monitorConfig.items():
        if instanceLabel not in recordByLabel:
            raise RuntimeError(f"monitorConfig includes unknown fiber: {instanceLabel}")

        record = recordByLabel[instanceLabel]
        fiber = record.fiber
        cleanLabel = utils.sanitizeLabel(instanceLabel)

        recordNai = getFiberChangeFlag(fiber, "changesNai", default=False)
        recordNao = getFiberChangeFlag(fiber, "changesNao", default=False)
        recordKi = getFiberChangeFlag(fiber, "changesKi", default=False)
        recordKo = getFiberChangeFlag(fiber, "changesKo", default=False)

        for compId in compIds:
            compId = int(compId)
            seg = utils.getCompSegment(fiber, compId, 0.5)
            prefix = f"{cleanLabel}_comp{compId}"

            specs.append((f"{prefix}_Vm_mV", seg._ref_v))

            if recordKi:
                addIfRefExists(specs, f"{prefix}_ki_mM", seg, "_ref_ki")

            if recordKo:
                addIfRefExists(specs, f"{prefix}_ko_mM", seg, "_ref_ko")

            if recordNai:
                addIfRefExists(specs, f"{prefix}_nai_mM", seg, "_ref_nai")

            if recordNao:
                addIfRefExists(specs, f"{prefix}_nao_mM", seg, "_ref_nao")

    return specs


# =============================================================================
# SNAPSHOT HELPERS
# =============================================================================

def collectCheckpointSnapshot(fiberRecords, monitorConfig):
    """
    Collect a one-row human-readable state snapshot at h.t.

    The snapshot uses the same selected compartments and ion change flags as
    makeWatchSpecs(). Calcium is intentionally excluded.
    """

    row = {"t_ms": float(h.t)}

    recordByLabel = {
        record.instanceLabel: record
        for record in fiberRecords
    }

    for instanceLabel, compIds in monitorConfig.items():
        if instanceLabel not in recordByLabel:
            continue

        record = recordByLabel[instanceLabel]
        fiber = record.fiber
        cleanLabel = utils.sanitizeLabel(instanceLabel)

        recordNai = getFiberChangeFlag(fiber, "changesNai", default=False)
        recordNao = getFiberChangeFlag(fiber, "changesNao", default=False)
        recordKi = getFiberChangeFlag(fiber, "changesKi", default=False)
        recordKo = getFiberChangeFlag(fiber, "changesKo", default=False)

        for compId in compIds:
            compId = int(compId)
            seg = utils.getCompSegment(fiber, compId, 0.5)
            prefix = f"{cleanLabel}_comp{compId}"

            row[f"{prefix}_Vm_mV"] = float(seg.v)

            if recordKi and hasattr(seg, "ki"):
                row[f"{prefix}_ki_mM"] = float(seg.ki)

            if recordKo and hasattr(seg, "ko"):
                row[f"{prefix}_ko_mM"] = float(seg.ko)

            if recordNai and hasattr(seg, "nai"):
                row[f"{prefix}_nai_mM"] = float(seg.nai)

            if recordNao and hasattr(seg, "nao"):
                row[f"{prefix}_nao_mM"] = float(seg.nao)

    return row


def writeSnapshotCsvAtomic(path: Path, snapshotRow):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = atomicPath(path)

    fieldnames = list(snapshotRow.keys())

    with open(tmp, "w", newline="", encoding="utf-8") as fp:
        writer = csv.DictWriter(fp, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerow(snapshotRow)
        fp.flush()
        os.fsync(fp.fileno())

    atomicReplace(tmp, path)


# =============================================================================
# MANUAL SAMPLING HELPERS
# =============================================================================

def readPointerValue(ref):
    """
    Read a scalar value from a NEURON pointer/reference object.

    Most _ref_ objects support ref[0]. Some scalar objects can be converted
    directly to float; that fallback is retained for robustness.
    """

    try:
        return float(ref[0])
    except Exception:
        return float(ref)


def makeRecordTimes(startMs, endMs, sampleDt, includeStart=True, includeEnd=True):
    """
    Build explicit sample times for one checkpoint/subchunk.

    Times are rounded to reduce floating-point filename and duplicate-row
    issues. sampleDt should usually be an integer multiple of h.dt.
    """

    startMs = float(startMs)
    endMs = float(endMs)
    sampleDt = float(sampleDt)

    if sampleDt <= 0:
        raise ValueError("sampleDt must be > 0")

    if endMs < startMs:
        raise ValueError("endMs must be >= startMs")

    nSteps = int(np.floor((endMs - startMs) / sampleDt + 1e-9))
    times = startMs + sampleDt * np.arange(nSteps + 1, dtype=float)

    if includeEnd and (len(times) == 0 or abs(times[-1] - endMs) > 1e-9):
        times = np.r_[times, endMs]

    if not includeStart:
        times = times[times > startMs + 1e-9]

    if not includeEnd:
        times = times[times < endMs - 1e-9]

    times = np.unique(np.round(times, 12))

    return times


def makeManualSampleBundle(watchSpecs, startMs, endMs, sampleDt, kind, includeStart=True):
    """
    Allocate one manual-sampling bundle.

    columns format:
        [(columnName, numpyArray), ...]

    The first column is t_ms and is initialized to the scheduled times.
    All other columns are filled by runManualSampleBundle().
    """

    times = makeRecordTimes(
        startMs=startMs,
        endMs=endMs,
        sampleDt=sampleDt,
        includeStart=includeStart,
        includeEnd=True,
    )

    columns = [("t_ms", np.array(times, dtype=float))]

    for colName, _ in watchSpecs:
        columns.append((colName, np.empty(len(times), dtype=float)))

    return {
        "kind": str(kind),
        "startMs": float(startMs),
        "endMs": float(endMs),
        "sampleDt": float(sampleDt),
        "times": np.array(times, dtype=float),
        "columns": columns,
        "nScheduled": int(len(times)),
    }


def runManualSampleBundle(bundle, watchSpecs, toleranceMs=1e-9):
    """
    Run one manual sampling bundle.

    For each scheduled sample time:
        - advance NEURON if the target time is meaningfully ahead
        - tolerate tiny h.t overshoot caused by fixed-step floating-point drift
        - read every watched pointer directly

    This avoids Vector.record and h.frecord_init entirely.
    """

    times = bundle["times"]
    columns = bundle["columns"]

    class _ToleranceConfig:
        pass

    toleranceConfig = _ToleranceConfig()
    toleranceConfig.toleranceMs = toleranceMs
    timeToleranceMs = getTimeToleranceMs(toleranceConfig)

    for i, targetT in enumerate(times):
        targetT = float(targetT)
        currentT = float(h.t)

        if targetT > currentT + timeToleranceMs:
            h.continuerun(targetT)

        elif targetT < currentT - timeToleranceMs:
            raise RuntimeError(
                f"Manual sampler target time {targetT:.12f} ms is behind "
                f"current h.t {currentT:.12f} ms by "
                f"{currentT - targetT:.12g} ms, exceeding tolerance "
                f"{timeToleranceMs:.12g} ms."
            )

        # For tolerated drift, do not try to run backward. Store the scheduled
        # time so CSV rows remain on the intended grid.
        columns[0][1][i] = targetT

        for j, (_, ref) in enumerate(watchSpecs, start=1):
            columns[j][1][i] = readPointerValue(ref)


# =============================================================================
# THRESHOLD EVENT DETECTION AND ROW FILTERING
# =============================================================================

def mergeEventTimes(eventTimes, minSeparationMs):
    if len(eventTimes) == 0:
        return []

    eventTimes = sorted(float(t) for t in eventTimes)
    merged = [eventTimes[0]]

    for eventTime in eventTimes[1:]:
        if eventTime - merged[-1] > minSeparationMs:
            merged.append(eventTime)

    return merged


def findThresholdEventTimesFromColumns(columns, loggerConfig):
    """
    Detect threshold events from one manual-sampled bundle's columns.
    """

    if not loggerConfig.thresholdEnabled:
        return []

    if len(columns) == 0:
        return []

    t = np.asarray(columns[0][1], dtype=float)

    if len(t) == 0:
        return []

    threshold = float(loggerConfig.thresholdValue)
    direction = str(loggerConfig.thresholdDirection).lower()
    eventTimes = []

    for colName, y in columns[1:]:
        if loggerConfig.thresholdColumnSubstring not in str(colName):
            continue

        y = np.asarray(y, dtype=float)

        if len(y) != len(t):
            raise RuntimeError(
                f"Threshold column {colName} has length {len(y)}, expected {len(t)}."
            )

        if len(y) == 0:
            continue

        if direction == "up":
            if y[0] >= threshold:
                eventTimes.append(float(t[0]))
            crossings = np.where((y[:-1] < threshold) & (y[1:] >= threshold))[0] + 1

        elif direction == "down":
            if y[0] <= threshold:
                eventTimes.append(float(t[0]))
            crossings = np.where((y[:-1] > threshold) & (y[1:] <= threshold))[0] + 1

        elif direction == "either":
            if y[0] >= threshold:
                eventTimes.append(float(t[0]))
            crossingsUp = np.where((y[:-1] < threshold) & (y[1:] >= threshold))[0] + 1
            crossingsDown = np.where((y[:-1] > threshold) & (y[1:] <= threshold))[0] + 1
            crossings = np.sort(np.concatenate([crossingsUp, crossingsDown]))

        else:
            raise ValueError(
                f"Unknown thresholdDirection {loggerConfig.thresholdDirection!r}. "
                "Use 'up', 'down', or 'either'."
            )

        for idx in crossings:
            eventTimes.append(float(t[idx]))

    minSeparationMs = max(float(loggerConfig.denseSampleDt), 1e-9)

    return mergeEventTimes(eventTimes, minSeparationMs)


def findThresholdEventTimesFromBundles(bundles, loggerConfig):
    """
    Detect threshold events from all sampled bundles in one checkpoint.
    """

    if not loggerConfig.thresholdEnabled:
        return []

    eventTimes = []

    for bundle in bundles:
        eventTimes.extend(
            findThresholdEventTimesFromColumns(
                columns=bundle["columns"],
                loggerConfig=loggerConfig,
            )
        )

    minSeparationMs = max(float(loggerConfig.denseSampleDt), 1e-9)

    return mergeEventTimes(eventTimes, minSeparationMs)


def isOnSampleGrid(t, sampleDt, toleranceMs):
    sampleDt = float(sampleDt)

    if sampleDt <= 0:
        return True

    k = round(float(t) / sampleDt)
    nearest = k * sampleDt

    return abs(float(t) - nearest) <= max(float(toleranceMs), 1e-6 * sampleDt)


def isInEventDenseWindow(t, loggerConfig):
    for eventTime in loggerConfig.denseEventTimes:
        windowStart = eventTime - loggerConfig.denseBeforeMs
        windowEnd = eventTime + loggerConfig.denseAfterMs

        if windowStart - loggerConfig.toleranceMs <= t <= windowEnd + loggerConfig.toleranceMs:
            return True

    return False


def getDensePhaseEndMs(chunkStartMs, chunkEndMs, loggerConfig):
    if loggerConfig.densePhaseDurationMs is None:
        return None

    denseEnd = float(chunkStartMs) + float(loggerConfig.densePhaseDurationMs)
    return min(float(denseEnd), float(chunkEndMs))


def isInDensePhase(t, chunkStartMs, chunkEndMs, loggerConfig):
    denseEnd = getDensePhaseEndMs(chunkStartMs, chunkEndMs, loggerConfig)

    if denseEnd is None:
        return False

    tol = float(loggerConfig.toleranceMs)
    return float(chunkStartMs) - tol <= float(t) <= denseEnd + tol


def makeKeepMask(t, loggerConfig, chunkStartMs=None, chunkEndMs=None):
    keep = np.zeros(len(t), dtype=bool)

    for i, ti in enumerate(t):
        ti = float(ti)

        useDense = isInEventDenseWindow(ti, loggerConfig)

        if chunkStartMs is not None and chunkEndMs is not None:
            useDense = useDense or isInDensePhase(
                t=ti,
                chunkStartMs=chunkStartMs,
                chunkEndMs=chunkEndMs,
                loggerConfig=loggerConfig,
            )

        if useDense:
            keep[i] = isOnSampleGrid(
                t=ti,
                sampleDt=loggerConfig.denseSampleDt,
                toleranceMs=loggerConfig.toleranceMs,
            )
        else:
            keep[i] = isOnSampleGrid(
                t=ti,
                sampleDt=loggerConfig.sparseSampleDt,
                toleranceMs=loggerConfig.toleranceMs,
            )

    if len(keep) > 0:
        keep[0] = True
        keep[-1] = True

    return keep


def makeEffectiveLoggerConfig(loggerConfig, chunkEventTimes):
    if chunkEventTimes is None:
        chunkEventTimes = []

    return VariableLoggerConfig(
        sparseSampleDt=loggerConfig.sparseSampleDt,
        denseSampleDt=loggerConfig.denseSampleDt,
        denseBeforeMs=loggerConfig.denseBeforeMs,
        denseAfterMs=loggerConfig.denseAfterMs,
        denseEventTimes=list(loggerConfig.denseEventTimes) + list(chunkEventTimes),
        densePhaseDurationMs=loggerConfig.densePhaseDurationMs,
        splitDenseSparseChunks=loggerConfig.splitDenseSparseChunks,
        includeDenseSparseBoundary=loggerConfig.includeDenseSparseBoundary,
        thresholdEnabled=loggerConfig.thresholdEnabled,
        thresholdValue=loggerConfig.thresholdValue,
        thresholdDirection=loggerConfig.thresholdDirection,
        thresholdColumnSubstring=loggerConfig.thresholdColumnSubstring,
        toleranceMs=loggerConfig.toleranceMs,
    )


# =============================================================================
# BUNDLE SELECTION
# =============================================================================

def needsDenseSourceSampling(loggerConfig):
    """
    Return True when mixed-mode output needs dense internal sampling.
    """

    return (
        bool(loggerConfig.thresholdEnabled)
        or len(loggerConfig.denseEventTimes) > 0
        or loggerConfig.densePhaseDurationMs is not None
    )


def makeRecorderBundlesForCheckpoint(watchSpecs, chunkStartMs, chunkEndMs, loggerConfig):
    """
    Make manual sample bundles for one checkpoint.

    Split mode:
        dense bundle:  chunkStart -> denseEnd at denseSampleDt
        sparse bundle: denseEnd -> chunkEnd at sparseSampleDt

    Mixed mode:
        one source bundle over the whole checkpoint. It samples at denseSampleDt
        if threshold/events/dense-phase logic requires dense source data;
        otherwise it samples at sparseSampleDt.
    """

    chunkStartMs = float(chunkStartMs)
    chunkEndMs = float(chunkEndMs)

    if chunkEndMs <= chunkStartMs + getTimeToleranceMs(loggerConfig):
        raise ValueError(
            f"Non-increasing checkpoint interval after time-drift tolerance: "
            f"{chunkStartMs} -> {chunkEndMs} ms "
            f"(tolerance {getTimeToleranceMs(loggerConfig):.12g} ms)"
        )

    bundles = []

    if bool(loggerConfig.splitDenseSparseChunks):
        if loggerConfig.densePhaseDurationMs is None:
            raise ValueError(
                "splitDenseSparseChunks=True requires "
                "loggerConfig.densePhaseDurationMs to be set."
            )

        denseEndMs = min(
            chunkStartMs + float(loggerConfig.densePhaseDurationMs),
            chunkEndMs,
        )

        if denseEndMs > chunkStartMs + 1e-12:
            bundles.append(
                makeManualSampleBundle(
                    watchSpecs=watchSpecs,
                    startMs=chunkStartMs,
                    endMs=denseEndMs,
                    sampleDt=loggerConfig.denseSampleDt,
                    kind="dense",
                    includeStart=True,
                )
            )

        if chunkEndMs > denseEndMs + 1e-12:
            bundles.append(
                makeManualSampleBundle(
                    watchSpecs=watchSpecs,
                    startMs=denseEndMs,
                    endMs=chunkEndMs,
                    sampleDt=loggerConfig.sparseSampleDt,
                    kind="sparse",
                    includeStart=bool(loggerConfig.includeDenseSparseBoundary),
                )
            )

        return bundles

    if needsDenseSourceSampling(loggerConfig):
        sampleDt = loggerConfig.denseSampleDt
        kind = "mixed_source_dense"
    else:
        sampleDt = loggerConfig.sparseSampleDt
        kind = "mixed_source_sparse"

    bundles.append(
        makeManualSampleBundle(
            watchSpecs=watchSpecs,
            startMs=chunkStartMs,
            endMs=chunkEndMs,
            sampleDt=sampleDt,
            kind=kind,
            includeStart=True,
        )
    )

    return bundles


# Backward-compatible alias for the name used in earlier notes.
def makeSplitRecorderBundlesForCheckpoint(
    watchSpecs,
    chunkStartMs,
    chunkEndMs,
    loggerConfig,
    checkpointIndex=None,
):
    return makeRecorderBundlesForCheckpoint(
        watchSpecs=watchSpecs,
        chunkStartMs=chunkStartMs,
        chunkEndMs=chunkEndMs,
        loggerConfig=loggerConfig,
    )


# =============================================================================
# CSV WRITING FOR MANUAL SAMPLE BUNDLES
# =============================================================================

def writeColumnsCsvAtomic(path: Path, columns):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = atomicPath(path)

    nRows = len(columns[0][1]) if len(columns) > 0 else 0

    with open(tmp, "w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)
        writer.writerow([name for name, _ in columns])

        for i in range(nRows):
            writer.writerow([arr[i] for _, arr in columns])

        fp.flush()
        os.fsync(fp.fileno())

    atomicReplace(tmp, path)


def writeColumnsWithMaskCsvAtomic(path: Path, columns, keepMask):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = atomicPath(path)

    nRows = len(columns[0][1]) if len(columns) > 0 else 0

    if len(keepMask) != nRows:
        raise RuntimeError(
            f"keepMask has length {len(keepMask)}, expected {nRows}."
        )

    with open(tmp, "w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)
        writer.writerow([name for name, _ in columns])

        for i in range(nRows):
            if keepMask[i]:
                writer.writerow([arr[i] for _, arr in columns])

        fp.flush()
        os.fsync(fp.fileno())

    atomicReplace(tmp, path)


def writeDirectBundleCsvAtomic(ckptDir: Path, bundle):
    """
    Write one explicit dense or sparse manual-sampling bundle directly to CSV.
    """

    ckptDir = Path(ckptDir)

    startTag = int(round(bundle["startMs"]))
    endTag = int(round(bundle["endMs"]))
    kind = str(bundle["kind"])

    chunkPath = ckptDir / f"chunk_{kind}_t{startTag:08d}_to_t{endTag:08d}ms.csv"
    writeColumnsCsvAtomic(chunkPath, bundle["columns"])

    return chunkPath, int(len(bundle["columns"][0][1]))


def writeMixedBundleCsvAtomic(ckptDir: Path, bundle, loggerConfig, chunkEventTimes=None):
    """
    Write one mixed sparse/dense CSV from a dense or sparse source bundle.
    """

    ckptDir = Path(ckptDir)

    startTag = int(round(bundle["startMs"]))
    endTag = int(round(bundle["endMs"]))
    chunkPath = ckptDir / f"chunk_t{startTag:08d}_to_t{endTag:08d}ms.csv"

    columns = bundle["columns"]
    t = np.asarray(columns[0][1], dtype=float)

    effectiveLoggerConfig = makeEffectiveLoggerConfig(loggerConfig, chunkEventTimes)

    keepMask = makeKeepMask(
        t=t,
        loggerConfig=effectiveLoggerConfig,
        chunkStartMs=bundle["startMs"],
        chunkEndMs=bundle["endMs"],
    )

    writeColumnsWithMaskCsvAtomic(chunkPath, columns, keepMask)

    return chunkPath, int(np.sum(keepMask))


# Compatibility wrapper for older internal call sites.
def writeExplicitBundleCsvAtomic(
    ckptDir: Path,
    checkpointIndex,
    bundle,
    loggerConfig,
    chunkEventTimes=None,
):
    if str(bundle["kind"]).startswith("mixed_source"):
        chunkPath, _ = writeMixedBundleCsvAtomic(
            ckptDir=ckptDir,
            bundle=bundle,
            loggerConfig=loggerConfig,
            chunkEventTimes=chunkEventTimes,
        )
        return chunkPath

    chunkPath, _ = writeDirectBundleCsvAtomic(ckptDir=ckptDir, bundle=bundle)
    return chunkPath


# =============================================================================
# CHECKPOINT DIRECTORY MANAGEMENT
# =============================================================================

def getCheckpointDir(baseDir: Path, checkpointIndex: int) -> Path:
    return Path(baseDir) / f"checkpoint_{int(checkpointIndex):06d}"


def prepareCheckpointDir(baseDir: Path, checkpointIndex: int) -> Path:
    ckptDir = getCheckpointDir(baseDir, checkpointIndex)
    completeMarker = ckptDir / "COMPLETE"

    if ckptDir.exists():
        if completeMarker.exists():
            raise FileExistsError(
                f"{ckptDir} already exists and is marked COMPLETE."
            )

        shutil.rmtree(ckptDir)

    ckptDir.mkdir(parents=True, exist_ok=False)

    return ckptDir


def markCheckpointComplete(ckptDir: Path):
    writeTextAtomic(Path(ckptDir) / "COMPLETE", "complete\n")


def makeLoggerConfigManifest(loggerConfig):
    return {
        "sparse_sample_dt_ms": float(loggerConfig.sparseSampleDt),
        "dense_sample_dt_ms": float(loggerConfig.denseSampleDt),
        "dense_before_ms": float(loggerConfig.denseBeforeMs),
        "dense_after_ms": float(loggerConfig.denseAfterMs),
        "dense_event_times_ms": [float(x) for x in loggerConfig.denseEventTimes],
        "dense_phase_duration_ms": (
            None if loggerConfig.densePhaseDurationMs is None
            else float(loggerConfig.densePhaseDurationMs)
        ),
        "split_dense_sparse_chunks": bool(loggerConfig.splitDenseSparseChunks),
        "include_dense_sparse_boundary": bool(loggerConfig.includeDenseSparseBoundary),
        "threshold_enabled": bool(loggerConfig.thresholdEnabled),
        "threshold_value": float(loggerConfig.thresholdValue),
        "threshold_direction": loggerConfig.thresholdDirection,
        "threshold_column_substring": loggerConfig.thresholdColumnSubstring,
        "manual_sampling": True,
        "uses_vector_record": False,
        "uses_frecord_init": False,
    }


def makeFilesManifest(statePath: Path, chunkFileRows, manifestPath: Path, snapshotPath: Path | None = None):
    files = {
        "neuron_state": Path(statePath).name,
        "chunks": [row["file"] for row in chunkFileRows],
        "manifest": Path(manifestPath).name,
    }

    if snapshotPath is not None:
        files["snapshot"] = Path(snapshotPath).name

    return files


# =============================================================================
# MAIN CHECKPOINT STEPS
# =============================================================================

def saveStateOnlyCheckpoint(
    checkpointIndex,
    checkpointTimeMs,
    baseOutdir,
    loggerConfig=None,
    reason="state_only",
):
    """
    Save only the NEURON state and a manifest.

    Used for t=0/restored-start checkpoints where there is no completed chunk
    yet.
    """

    checkpointTimeMs = float(checkpointTimeMs)
    ckptDir = prepareCheckpointDir(baseOutdir, checkpointIndex)

    timeTag = int(round(checkpointTimeMs))
    statePath = ckptDir / f"state_t{timeTag:08d}ms.sav"
    manifestPath = ckptDir / f"checkpoint_{int(checkpointIndex):06d}.json"

    saveNeuronStateAtomic(statePath)

    manifest = {
        "checkpoint_index": int(checkpointIndex),
        "checkpoint_type": "state_only",
        "reason": str(reason),
        "chunk_start_ms": None,
        "chunk_end_ms_requested": None,
        "t_ms_actual": float(h.t),
        "model_dt_ms": float(h.dt),
        "files": {
            "neuron_state": statePath.name,
            "chunks": [],
            "manifest": manifestPath.name,
        },
    }

    if loggerConfig is not None:
        manifest["logger_config"] = makeLoggerConfigManifest(loggerConfig)

    writeJsonAtomic(manifestPath, manifest)
    markCheckpointComplete(ckptDir)

    return ckptDir


def runOneCheckpoint(
    fiberRecords,
    watchSpecs,
    checkpointIndex,
    chunkStartMs,
    chunkEndMs,
    baseOutdir,
    monitorConfig,
    loggerConfig,
):
    """
    Run one checkpoint interval with manual scheduled sampling.

    This function intentionally does not create Vector.record objects and does
    not call h.frecord_init().
    """

    ckptDir = prepareCheckpointDir(baseOutdir, checkpointIndex)

    endTag = int(round(chunkEndMs))

    statePath = ckptDir / f"state_t{endTag:08d}ms.sav"
    snapshotPath = ckptDir / f"snapshot_t{endTag:08d}ms.csv"
    manifestPath = ckptDir / f"checkpoint_{checkpointIndex:06d}.json"

    bundles = makeRecorderBundlesForCheckpoint(
        watchSpecs=watchSpecs,
        chunkStartMs=chunkStartMs,
        chunkEndMs=chunkEndMs,
        loggerConfig=loggerConfig,
    )

    print(
        f"checkpoint_{checkpointIndex:06d}: "
        f"manual sampling {float(chunkStartMs):.6f} -> {float(chunkEndMs):.6f} ms "
        f"with {len(bundles)} bundle(s)",
        flush=True,
    )

    for bundle in bundles:
        print(
            f"  sample bundle {bundle['kind']}: "
            f"{bundle['startMs']:.6f} -> {bundle['endMs']:.6f} ms, "
            f"dt = {bundle['sampleDt']:.6f} ms, "
            f"scheduled samples = {bundle['nScheduled']}",
            flush=True,
        )

    # Run/sample each bundle in chronological order. Split dense/sparse bundles
    # are already constructed in chronological order. Boundary samples can be
    # duplicated intentionally when includeDenseSparseBoundary=True.
    for bundle in bundles:
        runManualSampleBundle(
            bundle=bundle,
            watchSpecs=watchSpecs,
            toleranceMs=loggerConfig.toleranceMs,
        )

        nRows = int(len(bundle["columns"][0][1]))
        print(
            f"  completed bundle {bundle['kind']}: rows = {nRows}, "
            f"h.t = {float(h.t):.6f} ms",
            flush=True,
        )

        if nRows == 0:
            raise RuntimeError(
                f"Manual sample bundle '{bundle['kind']}' has zero rows for "
                f"checkpoint_{checkpointIndex:06d}."
            )

    actualEndMs = float(h.t)
    expectedEndMs = float(chunkEndMs)
    endErrorMs = abs(actualEndMs - expectedEndMs)
    endToleranceMs = getTimeToleranceMs(loggerConfig)

    if endErrorMs > endToleranceMs:
        raise RuntimeError(
            f"checkpoint_{checkpointIndex:06d} ended at h.t = {actualEndMs:.12f} ms, "
            f"expected {expectedEndMs:.12f} ms. "
            f"Difference = {endErrorMs:.12g} ms, tolerance = {endToleranceMs:.12g} ms."
        )

    if endErrorMs > 1e-9:
        print(
            f"checkpoint_{checkpointIndex:06d}: tolerated h.t drift of "
            f"{endErrorMs:.12g} ms at checkpoint end "
            f"(requested {expectedEndMs:.12f} ms, actual {actualEndMs:.12f} ms).",
            flush=True,
        )

    chunkEventTimes = findThresholdEventTimesFromBundles(
        bundles=bundles,
        loggerConfig=loggerConfig,
    )

    chunkFileRows = []

    for bundle in bundles:
        if str(bundle["kind"]).startswith("mixed_source"):
            chunkPath, rowsWritten = writeMixedBundleCsvAtomic(
                ckptDir=ckptDir,
                bundle=bundle,
                loggerConfig=loggerConfig,
                chunkEventTimes=chunkEventTimes,
            )
            manifestKind = "mixed"
        else:
            chunkPath, rowsWritten = writeDirectBundleCsvAtomic(
                ckptDir=ckptDir,
                bundle=bundle,
            )
            manifestKind = str(bundle["kind"])

        chunkFileRows.append(
            {
                "kind": manifestKind,
                "rows": int(rowsWritten),
                "start_ms": float(bundle["startMs"]),
                "end_ms": float(bundle["endMs"]),
                "sample_dt_ms": float(bundle["sampleDt"]),
                "file": Path(chunkPath).name,
            }
        )

    snapshotRow = collectCheckpointSnapshot(
        fiberRecords=fiberRecords,
        monitorConfig=monitorConfig,
    )

    writeSnapshotCsvAtomic(snapshotPath, snapshotRow)
    saveNeuronStateAtomic(statePath)

    manifest = {
        "checkpoint_index": int(checkpointIndex),
        "checkpoint_type": "state_and_manual_sample_chunks",
        "chunk_start_ms": float(chunkStartMs),
        "chunk_end_ms_requested": float(chunkEndMs),
        "t_ms_actual": float(h.t),
        "model_dt_ms": float(h.dt),
        "logger_config": makeLoggerConfigManifest(loggerConfig),
        "detected_threshold_event_times_ms": [float(x) for x in chunkEventTimes],
        "files": makeFilesManifest(
            statePath=statePath,
            chunkFileRows=chunkFileRows,
            manifestPath=manifestPath,
            snapshotPath=snapshotPath,
        ),
        "chunk_files": chunkFileRows,
    }

    writeJsonAtomic(manifestPath, manifest)
    markCheckpointComplete(ckptDir)

    return ckptDir


# =============================================================================
# RESTART HELPERS
# =============================================================================

def findLatestCompleteCheckpoint(baseOutdir: Path):
    baseOutdir = Path(baseOutdir)

    if not baseOutdir.exists():
        return None

    completeDirs = []

    for path in baseOutdir.glob("checkpoint_*"):
        if path.is_dir() and (path / "COMPLETE").exists():
            completeDirs.append(path)

    if not completeDirs:
        return None

    completeDirs.sort()

    return completeDirs[-1]


def loadCheckpointManifest(ckptDir: Path):
    jsonFiles = sorted(Path(ckptDir).glob("checkpoint_*.json"))

    if len(jsonFiles) != 1:
        raise RuntimeError(f"Expected exactly one checkpoint_*.json in {ckptDir}")

    with open(jsonFiles[0], "r", encoding="utf-8") as fp:
        return json.load(fp)


def findStateFileInCheckpoint(ckptDir: Path) -> Path:
    ckptDir = Path(ckptDir)

    manifestPath = sorted(ckptDir.glob("checkpoint_*.json"))
    if len(manifestPath) == 1:
        try:
            manifest = loadCheckpointManifest(ckptDir)
            stateName = manifest.get("files", {}).get("neuron_state")
            if stateName:
                statePath = ckptDir / stateName
                if statePath.exists():
                    return statePath
        except Exception:
            pass

    stateFiles = sorted(ckptDir.glob("state_t*.sav"))

    if len(stateFiles) == 0:
        raise FileNotFoundError(f"No state_t*.sav file found in {ckptDir}")

    if len(stateFiles) > 1:
        raise RuntimeError(
            f"Multiple state_t*.sav files found in {ckptDir}. Expected exactly one."
        )

    return stateFiles[0]


def getStateFileFromCheckpoint(ckptDir: Path):
    return findStateFileInCheckpoint(ckptDir)


def parseCheckpointTimeFromStatePath(statePath: Path):
    match = re.search(r"state_t(\d+)ms\.sav$", Path(statePath).name)

    if match is None:
        return None

    return float(int(match.group(1)))