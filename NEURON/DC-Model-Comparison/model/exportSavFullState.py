# -*- coding: utf-8 -*-
"""
exportSavFullState.py

Rebuild the current NEURON fiber model, restore each checkpoint .sav file,
and export:

1. compartment_time_invariant_properties.csv
   One row per compartment. Includes structural properties and all discovered
   variables that do not change over the restored checkpoints.

2. time_variant_by_variable/<variable>.csv
   One file per time-varying variable. Rows are checkpoint times. Columns are
   compartment IDs, e.g. bellinger_aFiber_comp110.

3. time_variant_variable_catalog.csv
   List of time-varying variable files.

4. property_classification.csv
   Every discovered variable classified as "time_invariant" or "time_variant".

5. export_manifest.json
   Summary of what was exported.

Put this file next to main.py and run it from a fresh Python/NEURON process.

Example:
    python exportSavFullState.py --checkpoint-root "C:\\path\\to\\dc\\checkpoints" --simulation-kind dc

or:
    nrniv -python exportSavFullState.py --checkpoint-root "C:\\path\\to\\dc\\checkpoints" --simulation-kind dc
"""

from __future__ import annotations

from pathlib import Path
from collections import defaultdict
import argparse
import csv
import datetime
import json
import math
import os
import re

from neuron import h

# =============================================================================
# IMPORT EXISTING PROJECT MODULES
# =============================================================================
#
# Assumption:
#
#   model/
#       main.py
#       exportSavFullState.py   <-- this file
#       python/
#           utils.py
#           stimulation.py
#           checkpoint.py
#           fiberloader.py
#       neuron/
#           ...
#
# main.py already inserts model/python into sys.path, so importing main first
# makes utils/stimulation/checkpoint importable.

try:
    import main
    import utils
    import stimulation
    import checkpoint
except Exception as exc:
    raise RuntimeError(
        "Could not import project modules. Put exportSavFullState.py next "
        "to main.py and run it from a fresh Python/NEURON process."
    ) from exc


# =============================================================================
# USER DEFAULTS
# =============================================================================

defaultCheckpointRoot = None
defaultSimulationKind = "dc"       # "dc", "repetitivePulse", or "shortPulse"
defaultOutputDirName = "full_state_export_from_sav"

# If True, also write one giant long-format CSV:
#   one row = one checkpoint x one compartment
#
# This can get large. The per-variable files are usually better for MATLAB.
writeAllStateLongCsv = False

# Classification tolerances for deciding whether a numeric property is invariant.
invariantAbsTol = 1e-12
invariantRelTol = 1e-9

# Maximum number of components to try when a segment variable is array-like,
# e.g. extracellular xraxial[0], xg[0], xc[0].
maxVectorComponents = 8

MODEL_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = MODEL_ROOT.parent
DATA_ROOT = PROJECT_ROOT / "data"
# EXPERIMENT_ROOT = DATA_ROOT / "2026-07-16-14-12-54 bellinger tigerholm"
EXPERIMENT_ROOT = DATA_ROOT

# =============================================================================
# FILE HELPERS
# =============================================================================

def atomicPath(path: Path) -> Path:
    return path.with_name(path.name + ".tmp")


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


def writeRowsCsvAtomic(path: Path, rows: list[dict]):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    if len(rows) == 0:
        raise RuntimeError(f"No rows to write: {path}")

    fieldnames = []
    for row in rows:
        for key in row.keys():
            if key not in fieldnames:
                fieldnames.append(key)

    tmp = atomicPath(path)

    with open(tmp, "w", newline="", encoding="utf-8") as fp:
        writer = csv.DictWriter(fp, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
        fp.flush()
        os.fsync(fp.fileno())

    atomicReplace(tmp, path)


def writeTableCsvAtomic(path: Path, fieldnames: list[str], rows: list[dict]):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    tmp = atomicPath(path)

    with open(tmp, "w", newline="", encoding="utf-8") as fp:
        writer = csv.DictWriter(fp, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
        fp.flush()
        os.fsync(fp.fileno())

    atomicReplace(tmp, path)


def sanitizeFileToken(text) -> str:
    token = re.sub(r"[^A-Za-z0-9_]+", "_", str(text))
    token = token.strip("_")
    if token == "":
        token = "unnamed"
    return token


# =============================================================================
# CHECKPOINT DISCOVERY
# =============================================================================

def findCompleteCheckpointDirs(checkpointRoot: Path) -> list[Path]:
    checkpointRoot = Path(checkpointRoot)

    if not checkpointRoot.exists():
        raise FileNotFoundError(f"Checkpoint root does not exist: {checkpointRoot}")

    checkpointDirs = []

    # Allow either the parent folder or a single checkpoint folder.
    if checkpointRoot.is_dir() and (checkpointRoot / "COMPLETE").exists():
        if len(list(checkpointRoot.glob("state_t*.sav"))) > 0:
            return [checkpointRoot]

    for path in checkpointRoot.glob("checkpoint_*"):
        if path.is_dir() and (path / "COMPLETE").exists():
            checkpointDirs.append(path)

    checkpointDirs.sort()

    if len(checkpointDirs) == 0:
        raise RuntimeError(
            f"No complete checkpoint directories found under: {checkpointRoot}"
        )

    return checkpointDirs


def getCheckpointIndexFromDir(ckptDir: Path) -> int:
    match = re.search(r"checkpoint_(\d+)", Path(ckptDir).name)
    if match is None:
        return -1
    return int(match.group(1))


def findStateFileInCheckpoint(ckptDir: Path) -> Path:
    ckptDir = Path(ckptDir)
    stateFiles = sorted(ckptDir.glob("state_t*.sav"))

    if len(stateFiles) == 0:
        raise FileNotFoundError(f"No state_t*.sav file found in {ckptDir}")

    if len(stateFiles) > 1:
        raise RuntimeError(
            f"Multiple state_t*.sav files found in {ckptDir}. "
            "Expected exactly one."
        )

    return stateFiles[0]


def readManifestIfPresent(ckptDir: Path):
    jsonFiles = sorted(Path(ckptDir).glob("checkpoint_*.json"))

    if len(jsonFiles) == 0:
        return None

    if len(jsonFiles) > 1:
        print(f"Warning: multiple checkpoint_*.json files in {ckptDir}; using first.")

    with open(jsonFiles[0], "r", encoding="utf-8") as fp:
        return json.load(fp)


def safeManifestFloat(value, default=math.nan):
    """
    Convert manifest values to float while tolerating None/missing fields.

    New manual-sampling checkpoints and state-only checkpoints may have
    chunk_start_ms or chunk_end_ms_requested set to null.
    """

    if value is None:
        return default

    try:
        return float(value)
    except Exception:
        return default


def getNominalCheckpointTime(manifest, stateFile: Path):
    """
    Choose a clean time value for exported tables.

    Prefer the requested checkpoint end time when present because it is the
    planned schedule value. Fall back to manifest t_ms_actual, then to the
    state filename, then to h.t.
    """

    if manifest is not None:
        for key in ("chunk_end_ms_requested", "t_ms_actual", "checkpoint_time_ms"):
            value = safeManifestFloat(manifest.get(key), default=math.nan)
            if not math.isnan(value):
                return value

    parsed = checkpoint.parseCheckpointTimeFromStatePath(stateFile)
    if parsed is not None:
        return float(parsed)

    return float(h.t)


# =============================================================================
# MODEL RECREATION
# =============================================================================

def buildModelForRestore(simulationKind: str):
    """
    Rebuild the model structure needed before restoring SaveState files.

    For the current checkpoint logger, checkpointed DC and repetitive-pulse
    runs use manual sampling. They do not create Vector.record objects and do
    not call h.frecord_init(). Therefore this restore setup recreates the
    fibers and stimulation/field configuration, but not checkpoint recorders.

    Short-pulse output still uses Vector.record, so that branch keeps the old
    recorder setup.
    """

    simulationKind = str(simulationKind)

    options = main.SimOptions()

    fiberInputs = main.buildFiberInputs(options)

    loader = main.fiberloader.NEURONFiberLoader(
        modelRoot=main.NEURON_ROOT,
        dt=options.dt,
    )

    loader.setupNeuron()
    loader.loadSharedMechanisms("stimulation")

    fiberRecords = loader.buildFibers(fiberInputs)

    main.printFiberSummary(fiberRecords)

    extraObjects = {}

    if simulationKind == "dc":
        stimulation.resetFibersToRest(fiberRecords)

        stimulation.setupDcFields(
            fiberRecords=fiberRecords,
            zHeight=options.zHeight,
            amp=options.amp,
        )

        denseSampleDt = main.getDenseSampleDt(options)

        dcDensePhaseDurationMs = getattr(options, "dcDensePhaseDurationMs", None)

        loggerConfig = checkpoint.VariableLoggerConfig(
            sparseSampleDt=options.sparseSampleDt,
            denseSampleDt=denseSampleDt,

            denseBeforeMs=options.denseBeforeMs,
            denseAfterMs=options.denseAfterMs,
            denseEventTimes=[],

            densePhaseDurationMs=dcDensePhaseDurationMs,
            splitDenseSparseChunks=(dcDensePhaseDurationMs is not None),
            includeDenseSparseBoundary=True,

            thresholdEnabled=True,
            thresholdValue=-15.0,
            thresholdDirection="up",
            thresholdColumnSubstring="_Vm_mV",
        )

        monitorConfig = stimulation.makeDcMonitorConfig(
            fiberRecords=fiberRecords,
            nRightNodes=5,
        )

        watchSpecs = checkpoint.makeWatchSpecs(
            fiberRecords=fiberRecords,
            monitorConfig=monitorConfig,
        )

        extraObjects["loggerConfig"] = loggerConfig
        extraObjects["monitorConfig"] = monitorConfig
        extraObjects["watchSpecs"] = watchSpecs

        h.finitialize()

    elif simulationKind == "repetitivePulse":
        pulseOptions = main.getOrCreatePulseOptions(
            options=options,
            pulsePer=options.repetitivePulsePer,
        )

        stimulation.resetFibersToRest(fiberRecords)

        siteMap = stimulation.makeComparablePulseSiteMap(
            fiberRecords=fiberRecords,
            injectedNodeIdx=options.injectedNodeIdx,
        )

        stims = stimulation.setupPulseStimulationForFibers(
            fiberRecords=fiberRecords,
            siteMap=siteMap,
            pulseOptions=pulseOptions,
            pulseRunT=options.repetitivePulseRunT,
            pulseAmpByInstanceLabel=options.pulseAmpByInstanceLabel,
            pulseAmpByModelKey=options.pulseAmpByModelKey,
        )

        pulseOnsets = stimulation.makePulseOnsetTimes(
            pulseOptions=pulseOptions,
            runT=options.repetitivePulseRunT,
        )

        monitorConfig = stimulation.makeRepetitivePulseMonitorConfig(
            fiberRecords=fiberRecords,
            injectedNodeIdx=options.injectedNodeIdx,
        )

        watchSpecs = checkpoint.makeWatchSpecs(
            fiberRecords=fiberRecords,
            monitorConfig=monitorConfig,
        )

        denseSampleDt = main.getDenseSampleDt(options)

        loggerConfig = checkpoint.VariableLoggerConfig(
            sparseSampleDt=options.sparseSampleDt,
            denseSampleDt=denseSampleDt,

            densePhaseDurationMs=options.repetitiveDenseDurationMs,
            splitDenseSparseChunks=True,
            includeDenseSparseBoundary=True,

            denseBeforeMs=options.denseBeforeMs,
            denseAfterMs=options.denseAfterMs,

            denseEventTimes=[],
            thresholdEnabled=False,
            thresholdValue=-15.0,
            thresholdDirection="up",
            thresholdColumnSubstring="_Vm_mV",
        )

        extraObjects["pulseOptions"] = pulseOptions
        extraObjects["siteMap"] = siteMap
        extraObjects["stims"] = stims
        extraObjects["pulseOnsets"] = pulseOnsets
        extraObjects["loggerConfig"] = loggerConfig
        extraObjects["monitorConfig"] = monitorConfig
        extraObjects["watchSpecs"] = watchSpecs

        h.finitialize()

    elif simulationKind == "shortPulse":
        pulseOptions = main.getOrCreatePulseOptions(
            options=options,
            pulsePer=options.shortPulsePer,
        )

        stimulation.resetFibersToRest(fiberRecords)

        siteMap = stimulation.makeComparablePulseSiteMap(
            fiberRecords=fiberRecords,
            injectedNodeIdx=options.injectedNodeIdx,
        )

        stims = stimulation.setupPulseStimulationForFibers(
            fiberRecords=fiberRecords,
            siteMap=siteMap,
            pulseOptions=pulseOptions,
            pulseRunT=options.shortPulseRunT,
            pulseAmpByInstanceLabel=options.pulseAmpByInstanceLabel,
            pulseAmpByModelKey=options.pulseAmpByModelKey,
        )

        denseSampleDt = main.getDenseSampleDt(options)

        tVec, recs = stimulation.setupShortPulseRecorders(
            fiberRecords=fiberRecords,
            siteMap=siteMap,
            sampleDt=denseSampleDt,
        )

        extraObjects["pulseOptions"] = pulseOptions
        extraObjects["siteMap"] = siteMap
        extraObjects["stims"] = stims
        extraObjects["tVec"] = tVec
        extraObjects["recs"] = recs

        h.finitialize()
        h.frecord_init()

    else:
        raise ValueError(
            f"Unknown simulationKind={simulationKind!r}. "
            "Use 'dc', 'repetitivePulse', or 'shortPulse'."
        )

    return options, loader, fiberRecords, extraObjects


# =============================================================================
# VARIABLE DISCOVERY / READING
# =============================================================================

baseSegmentVariables = [
    # Membrane voltage is not a MOD RANGE variable, but it is the most important
    # time-varying segment state for your plots.
    "v",

    # Core per-segment/section values.
    "diam",
    "cm",
    "Ra",

    # Extracellular mechanism names. Some are array-like in NEURON.
    "e_extracellular",
    "vext",
    "xraxial",
    "xg",
    "xc",

    # Common currents/ionic variables. Some may also be found through psection().
    "i_cap",
    "i_membrane",
    "i_membrane_",
    "ina",
    "ik",
    "ena",
    "ek",
    "nai",
    "nao",
    "ki",
    "ko",
]


def stripMechanismSuffix(varName: str, mechName: str) -> str:
    varName = str(varName)
    mechName = str(mechName)

    suffix = "_" + mechName

    if varName.endswith(suffix):
        return varName[:-len(suffix)]

    return varName


def makeMechanismColumnName(varName: str, mechName: str) -> str:
    """
    Convert psection mechanism variable info into a Python/CSV column name.

    Examples:
        varName='m', mechName='nav18'       -> 'm_nav18'
        varName='m_nav18', mechName='nav18' -> 'm_nav18'
    """

    base = stripMechanismSuffix(varName, mechName)

    if mechName in ("", "None", None):
        return str(base)

    return f"{base}_{mechName}"


def getSectionVariableEntries(sec):
    """
    Discover segment-level variables from sec.psection() plus a small core list.

    Returns entries with:
        source
        mechanism
        variable
        raw_variable
        column_name
        candidates
    """

    entries = []

    # 1. Core segment variables.
    for name in baseSegmentVariables:
        entries.append(
            {
                "source": "segment",
                "mechanism": "",
                "variable": name,
                "raw_variable": name,
                "column_name": name,
                "candidates": [name],
            }
        )

    # 2. Mechanism and ion variables reported by psection().
    try:
        ps = sec.psection()
    except Exception:
        ps = {}

    densityMechs = ps.get("density_mechs", {})
    for mechName, varDict in densityMechs.items():
        mechName = str(mechName)

        for rawVarName in varDict.keys():
            rawVarName = str(rawVarName)
            baseVarName = stripMechanismSuffix(rawVarName, mechName)
            columnName = makeMechanismColumnName(rawVarName, mechName)

            candidates = [
                columnName,
                rawVarName,
                f"{baseVarName}_{mechName}",
                baseVarName,
            ]

            # Remove duplicate candidates while preserving order.
            cleanCandidates = []
            for candidate in candidates:
                if candidate not in cleanCandidates:
                    cleanCandidates.append(candidate)

            entries.append(
                {
                    "source": "density_mech",
                    "mechanism": mechName,
                    "variable": baseVarName,
                    "raw_variable": rawVarName,
                    "column_name": columnName,
                    "candidates": cleanCandidates,
                }
            )

    ions = ps.get("ions", {})
    for ionName, varDict in ions.items():
        ionName = str(ionName)

        for rawVarName in varDict.keys():
            rawVarName = str(rawVarName)

            entries.append(
                {
                    "source": "ion",
                    "mechanism": ionName,
                    "variable": rawVarName,
                    "raw_variable": rawVarName,
                    "column_name": rawVarName,
                    "candidates": [rawVarName],
                }
            )

    # Deduplicate by column_name/source/mechanism.
    seen = set()
    uniqueEntries = []

    for entry in entries:
        key = (
            entry["source"],
            entry["mechanism"],
            entry["column_name"],
        )

        if key in seen:
            continue

        seen.add(key)
        uniqueEntries.append(entry)

    return uniqueEntries


def flattenValue(columnName: str, value):
    """
    Convert scalar or small array-like NEURON value to CSV column/value pairs.

    Scalar:
        xraxial -> {"xraxial": value}

    Array-like:
        xraxial -> {"xraxial_0": value0, "xraxial_1": value1, ...}
    """

    columnName = str(columnName)

    if callable(value):
        return {}

    try:
        return {columnName: float(value)}
    except Exception:
        pass

    out = {}

    # Try len(value), useful for Python sequences.
    try:
        n = len(value)
        n = min(int(n), maxVectorComponents)

        for i in range(n):
            try:
                out[f"{columnName}_{i}"] = float(value[i])
            except Exception:
                pass

        return out
    except Exception:
        pass

    # Try indexed HocObject-like values without len().
    for i in range(maxVectorComponents):
        try:
            out[f"{columnName}_{i}"] = float(value[i])
        except Exception:
            break

    return out


def readEntryFromSegment(seg, entry):
    """
    Read a discovered entry from a segment.

    Returns:
        dict of column_name -> float

    Handles both:
        seg.m_nav18
        seg.nav18.m
        seg.xraxial[0]
    """

    columnName = entry["column_name"]
    mechName = entry["mechanism"]

    # Try direct segment attributes.
    for candidate in entry["candidates"]:
        if hasattr(seg, candidate):
            try:
                value = getattr(seg, candidate)
                out = flattenValue(columnName, value)
                if len(out) > 0:
                    return out
            except Exception:
                pass

    # Try mechanism object, e.g. seg.nav18.m.
    if mechName and hasattr(seg, mechName):
        try:
            mechObj = getattr(seg, mechName)

            for candidate in [
                entry["variable"],
                entry["raw_variable"],
                stripMechanismSuffix(entry["raw_variable"], mechName),
            ]:
                if hasattr(mechObj, candidate):
                    value = getattr(mechObj, candidate)
                    out = flattenValue(columnName, value)
                    if len(out) > 0:
                        return out

        except Exception:
            pass

    return {}


def safeSectionTypeAndIndex(sec):
    try:
        sectionType, sectionTypeIndex = utils.getSectionTypeAndIndex(sec)
        return sectionType, int(sectionTypeIndex)
    except Exception:
        return "unknown", -1


def safeArea(sec, x=0.5):
    try:
        return float(h.area(float(x), sec=sec))
    except Exception:
        return math.nan


def safeRi(sec, x=0.5):
    try:
        return float(h.ri(float(x), sec=sec))
    except Exception:
        return math.nan


def collectOneCompartmentRow(record, compIdx):
    """
    Collect all readable segment/range variables for one compartment at current h.t.
    """

    fiber = record.fiber
    cleanFiber = utils.sanitizeLabel(record.instanceLabel)

    compIdx = int(compIdx)
    sec = utils.getCompSection(fiber, compIdx)
    seg = sec(0.5)

    x0, x1 = utils.getFiberCompartmentBounds(fiber, compIdx)
    xc = 0.5 * (x0 + x1)

    sectionType, sectionTypeIndex = safeSectionTypeAndIndex(sec)

    row = {
        "fiber": cleanFiber,
        "author": str(record.authorName),
        "fiber_type": str(record.fiberTypeLabel),

        "comp_idx": int(compIdx),
        "comp_uid": f"{cleanFiber}_comp{compIdx}",

        "section_type": sectionType,
        "section_type_index": int(sectionTypeIndex),
        "section_name": sec.name(),

        "x0_um": float(x0),
        "x1_um": float(x1),
        "xc_um": float(xc),

        "L_um": float(sec.L),
        "Ra_ohm_cm": float(sec.Ra),
        "nseg": int(sec.nseg),
        "area_um2": safeArea(sec, 0.5),
        "ri_MOhm": safeRi(sec, 0.5),
    }

    # Per-segment diameter and capacitance are often the values of interest,
    # even when section-level L/Ra are fixed.
    try:
        row["diam_um"] = float(seg.diam)
    except Exception:
        pass

    try:
        row["cm_uF_per_cm2"] = float(seg.cm)
    except Exception:
        pass

    entries = getSectionVariableEntries(sec)

    for entry in entries:
        values = readEntryFromSegment(seg, entry)

        for key, value in values.items():
            row[key] = value

    return row


def collectCurrentFullStateRows(fiberRecords):
    rows = []

    for record in fiberRecords:
        nComps = utils.getFiberNComps(record.fiber)

        for compIdx in range(nComps):
            rows.append(
                collectOneCompartmentRow(
                    record=record,
                    compIdx=compIdx,
                )
            )

    return rows


# =============================================================================
# CLASSIFICATION
# =============================================================================

identityColumns = [
    "fiber",
    "author",
    "fiber_type",
    "comp_idx",
    "comp_uid",
    "section_type",
    "section_type_index",
    "section_name",
    "x0_um",
    "x1_um",
    "xc_um",
]

timeMetadataColumns = [
    "checkpoint_index",
    "t_ms",
    "t_ms_restored",
    "t_ms_actual_manifest",
    "chunk_start_ms",
    "chunk_end_ms_requested",
    "checkpoint_type",
    "manual_sampling",
    "state_file",
]


def isNanLike(value) -> bool:
    if value is None:
        return True

    try:
        return math.isnan(float(value))
    except Exception:
        return False


def numericValuesEqual(a, b, absTol=invariantAbsTol, relTol=invariantRelTol) -> bool:
    if isNanLike(a) and isNanLike(b):
        return True

    try:
        a = float(a)
        b = float(b)
    except Exception:
        return a == b

    return math.isclose(a, b, abs_tol=absTol, rel_tol=relTol)


def classifyProperties(allRows):
    """
    Classify every non-identity, non-time metadata column as time-invariant
    or time-variant.

    A variable is time-invariant only if it is unchanged across all checkpoints
    for every compartment where it appears.
    """

    rowsByComp = defaultdict(list)

    for row in allRows:
        rowsByComp[row["comp_uid"]].append(row)

    allColumns = []
    for row in allRows:
        for key in row.keys():
            if key not in allColumns:
                allColumns.append(key)

    excluded = set(identityColumns + timeMetadataColumns)

    candidateColumns = [
        key for key in allColumns
        if key not in excluded
    ]

    invariantColumns = []
    variantColumns = []
    classificationRows = []

    for col in candidateColumns:
        invariant = True
        nPresent = 0

        for _compUid, rows in rowsByComp.items():
            if len(rows) <= 1:
                if col in rows[0] and not isNanLike(rows[0].get(col, math.nan)):
                    nPresent += 1
                continue

            reference = rows[0].get(col, math.nan)

            if not isNanLike(reference):
                nPresent += 1

            for row in rows[1:]:
                value = row.get(col, math.nan)

                if not isNanLike(value):
                    nPresent += 1

                if not numericValuesEqual(reference, value):
                    invariant = False
                    break

            if not invariant:
                break

        if invariant:
            invariantColumns.append(col)
            propClass = "time_invariant"
        else:
            variantColumns.append(col)
            propClass = "time_variant"

        classificationRows.append(
            {
                "property": col,
                "classification": propClass,
                "n_present_values": int(nPresent),
            }
        )

    return invariantColumns, variantColumns, classificationRows


def getFirstRowsByComp(allRows):
    first = {}

    for row in allRows:
        compUid = row["comp_uid"]
        if compUid not in first:
            first[compUid] = row

    return first


# =============================================================================
# OUTPUT WRITERS
# =============================================================================

def writeInvariantProperties(outputRoot, allRows, invariantColumns):
    outputRoot = Path(outputRoot)

    firstRowsByComp = getFirstRowsByComp(allRows)

    rows = []

    fieldnames = []
    for key in identityColumns:
        if key not in fieldnames:
            fieldnames.append(key)

    for key in invariantColumns:
        if key not in fieldnames:
            fieldnames.append(key)

    for compUid in sorted(firstRowsByComp.keys()):
        sourceRow = firstRowsByComp[compUid]

        outRow = {}

        for key in fieldnames:
            outRow[key] = sourceRow.get(key, math.nan)

        rows.append(outRow)

    outPath = outputRoot / "compartment_time_invariant_properties.csv"
    writeTableCsvAtomic(outPath, fieldnames, rows)

    return outPath


def writePropertyClassification(outputRoot, classificationRows):
    outPath = Path(outputRoot) / "property_classification.csv"

    writeRowsCsvAtomic(outPath, classificationRows)

    return outPath


def writeAllStateLongIfRequested(outputRoot, allRows):
    if not writeAllStateLongCsv:
        return None

    outPath = Path(outputRoot) / "all_compartment_state_long.csv"
    writeRowsCsvAtomic(outPath, allRows)

    return outPath


def writeTimeVariantByVariable(outputRoot, allRows, variantColumns):
    """
    Write one CSV per time-varying property.

    Each file:
        t_ms, checkpoint_index, bellinger_aFiber_comp0, ..., tigerholm_cFiber_compN
    """

    outputRoot = Path(outputRoot)
    varDir = outputRoot / "time_variant_by_variable"
    varDir.mkdir(parents=True, exist_ok=True)

    rowsByTime = defaultdict(dict)
    compUids = []

    for row in allRows:
        compUid = row["comp_uid"]

        if compUid not in compUids:
            compUids.append(compUid)

        key = (
            float(row.get("t_ms", math.nan)),
            int(row.get("checkpoint_index", -1)),
        )

        rowsByTime[key][compUid] = row

    sortedTimeKeys = sorted(rowsByTime.keys())

    catalogRows = []

    for varName in variantColumns:
        safeVar = sanitizeFileToken(varName)
        fileName = f"{safeVar}.csv"
        outPath = varDir / fileName

        fieldnames = ["t_ms", "checkpoint_index"] + compUids
        outRows = []

        nPresentValues = 0

        for tMs, checkpointIndex in sortedTimeKeys:
            outRow = {
                "t_ms": tMs,
                "checkpoint_index": checkpointIndex,
            }

            compRows = rowsByTime[(tMs, checkpointIndex)]

            for compUid in compUids:
                value = math.nan

                if compUid in compRows:
                    value = compRows[compUid].get(varName, math.nan)

                if not isNanLike(value):
                    nPresentValues += 1

                outRow[compUid] = value

            outRows.append(outRow)

        writeTableCsvAtomic(outPath, fieldnames, outRows)

        catalogRows.append(
            {
                "property": varName,
                "file": str(Path("time_variant_by_variable") / fileName),
                "n_present_values": int(nPresentValues),
                "n_time_rows": int(len(outRows)),
                "n_compartment_columns": int(len(compUids)),
            }
        )

    catalogPath = outputRoot / "time_variant_variable_catalog.csv"

    if len(catalogRows) > 0:
        writeRowsCsvAtomic(catalogPath, catalogRows)
    else:
        writeTableCsvAtomic(
            catalogPath,
            ["property", "file", "n_present_values", "n_time_rows", "n_compartment_columns"],
            [],
        )

    return varDir, catalogPath


def writeCompartmentIdMap(outputRoot, allRows):
    outputRoot = Path(outputRoot)
    firstRowsByComp = getFirstRowsByComp(allRows)

    fields = identityColumns + [
        "L_um",
        "Ra_ohm_cm",
        "nseg",
        "area_um2",
        "ri_MOhm",
        "diam_um",
        "cm_uF_per_cm2",
    ]

    rows = []

    for compUid in sorted(firstRowsByComp.keys()):
        sourceRow = firstRowsByComp[compUid]
        outRow = {key: sourceRow.get(key, math.nan) for key in fields}
        rows.append(outRow)

    outPath = outputRoot / "compartment_id_map.csv"
    writeTableCsvAtomic(outPath, fields, rows)

    return outPath


# =============================================================================
# MAIN EXPORT LOOP
# =============================================================================

def exportSavFullState(
    checkpointRoot: Path,
    outputRoot: Path,
    simulationKind: str,
):
    checkpointRoot = Path(checkpointRoot)
    outputRoot = Path(outputRoot)

    outputRoot.mkdir(parents=True, exist_ok=True)

    checkpointDirs = findCompleteCheckpointDirs(checkpointRoot)

    print("\nExport settings:")
    print(f"  checkpoint root:  {checkpointRoot}")
    print(f"  output root:      {outputRoot}")
    print(f"  simulation kind:  {simulationKind}")
    print(f"  checkpoints:      {len(checkpointDirs)}")

    _options, _loader, fiberRecords, _extraObjects = buildModelForRestore(
        simulationKind=simulationKind,
    )

    allRows = []
    restoredStateFiles = []

    for ckptDir in checkpointDirs:
        checkpointIndex = getCheckpointIndexFromDir(ckptDir)
        stateFile = findStateFileInCheckpoint(ckptDir)
        manifest = readManifestIfPresent(ckptDir)

        print(f"\nRestoring checkpoint_{checkpointIndex:06d}: {stateFile.name}")

        checkpoint.restoreNeuronState(stateFile)

        tMsActual = float(h.t)
        tMsNominal = getNominalCheckpointTime(manifest, stateFile)

        rows = collectCurrentFullStateRows(fiberRecords)

        for row in rows:
            row["checkpoint_index"] = int(checkpointIndex)

            # Use the clean planned checkpoint time for table indexing. Keep
            # the restored h.t separately because NEURON may have tiny drift.
            row["t_ms"] = float(tMsNominal)
            row["t_ms_restored"] = float(tMsActual)
            row["state_file"] = stateFile.name

            if manifest is not None:
                row["t_ms_actual_manifest"] = safeManifestFloat(
                    manifest.get("t_ms_actual"),
                    default=math.nan,
                )
                row["chunk_start_ms"] = safeManifestFloat(
                    manifest.get("chunk_start_ms"),
                    default=math.nan,
                )
                row["chunk_end_ms_requested"] = safeManifestFloat(
                    manifest.get("chunk_end_ms_requested"),
                    default=math.nan,
                )
                row["checkpoint_type"] = manifest.get("checkpoint_type", "")
                row["manual_sampling"] = bool(
                    manifest.get("logger_config", {}).get("manual_sampling", False)
                )

        allRows.extend(rows)
        restoredStateFiles.append(str(stateFile))

        print(f"  h.t restored: {tMsActual:.12g} ms")
        print(f"  t_ms exported: {tMsNominal:.12g} ms")
        print(f"  rows collected: {len(rows)}")

    print("\nClassifying properties...")
    invariantColumns, variantColumns, classificationRows = classifyProperties(allRows)

    if len(checkpointDirs) == 1:
        print(
            "Warning: only one checkpoint was restored. All discovered properties "
            "will classify as time-invariant because there is no second time point."
        )

    print(f"  time-invariant properties: {len(invariantColumns)}")
    print(f"  time-variant properties:   {len(variantColumns)}")

    print("\nWriting outputs...")

    compartmentMapPath = writeCompartmentIdMap(outputRoot, allRows)
    invariantPath = writeInvariantProperties(outputRoot, allRows, invariantColumns)
    classificationPath = writePropertyClassification(outputRoot, classificationRows)
    allLongPath = writeAllStateLongIfRequested(outputRoot, allRows)
    varDir, catalogPath = writeTimeVariantByVariable(outputRoot, allRows, variantColumns)

    exportManifest = {
        "created_at": datetime.datetime.now().isoformat(),
        "checkpoint_root": str(checkpointRoot),
        "output_root": str(outputRoot),
        "simulation_kind": simulationKind,
        "n_checkpoints": len(checkpointDirs),
        "n_rows_collected": len(allRows),
        "n_time_invariant_properties": len(invariantColumns),
        "n_time_variant_properties": len(variantColumns),
        "restored_state_files": restoredStateFiles,
        "files": {
            "compartment_id_map": compartmentMapPath.name,
            "time_invariant_properties": invariantPath.name,
            "property_classification": classificationPath.name,
            "time_variant_catalog": catalogPath.name,
            "time_variant_by_variable_dir": varDir.name,
            "all_compartment_state_long": None if allLongPath is None else allLongPath.name,
        },
    }

    manifestPath = outputRoot / "export_manifest.json"
    writeJsonAtomic(manifestPath, exportManifest)

    print(f"  wrote: {compartmentMapPath}")
    print(f"  wrote: {invariantPath}")
    print(f"  wrote: {classificationPath}")
    print(f"  wrote: {catalogPath}")
    print(f"  wrote variable files under: {varDir}")
    print(f"  wrote: {manifestPath}")

    print("\nExport complete.")

    return exportManifest


# =============================================================================
# CLI
# =============================================================================

def parseArgs():
    parser = argparse.ArgumentParser(
        description="Restore NEURON .sav checkpoints and export full compartment state CSVs."
    )

    parser.add_argument(
        "--checkpoint-root",
        dest="checkpointRoot",
        type=str,
        default=defaultCheckpointRoot,
        help=(
            "Folder containing checkpoint_000001, checkpoint_000002, ... "
            "or one single checkpoint folder."
        ),
    )

    parser.add_argument(
        "--output-root",
        dest="outputRoot",
        type=str,
        default=None,
        help=(
            "Output folder. Default: checkpointRoot parent / "
            f"{defaultOutputDirName}"
        ),
    )

    parser.add_argument(
        "--simulation-kind",
        dest="simulationKind",
        type=str,
        default=defaultSimulationKind,
        choices=["dc", "repetitivePulse", "shortPulse"],
        help="Which model setup to recreate before restoring SaveState files.",
    )

    return parser.parse_args()


def mainExport():
    args = parseArgs()

    if args.checkpointRoot is None:
        raise ValueError(
            "You must provide --checkpoint-root or set defaultCheckpointRoot "
            "at the top of this file."
        )

    checkpointRoot = Path(args.checkpointRoot).resolve()

    if args.outputRoot is None:
        outputRoot = checkpointRoot.parent / defaultOutputDirName
    else:
        outputRoot = Path(args.outputRoot).resolve()

    exportSavFullState(
        checkpointRoot=checkpointRoot,
        outputRoot=outputRoot,
        simulationKind=args.simulationKind,
    )


if __name__ == "__main__":
    exportSavFullState(
        checkpointRoot= EXPERIMENT_ROOT / defaultSimulationKind / "checkpoints",
        outputRoot= EXPERIMENT_ROOT / defaultSimulationKind / "fullStateExport",
        simulationKind= defaultSimulationKind,
    )