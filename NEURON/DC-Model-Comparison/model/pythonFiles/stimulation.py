# -*- coding: utf-8 -*-

from dataclasses import dataclass, replace
from pathlib import Path
import math
import csv
import json
import os

import numpy as np
from neuron import h

import utils


# =============================================================================
# PULSE OPTIONS
# =============================================================================

@dataclass
class PulseOptions:
    delay: float = 2.0
    dur: float = 0.5
    per: float = 500.0
    ipi: float = 0.1
    amp: float = 5.0

    # "biphasic" or "monophasic"
    pulseType: str = "monophasic"

    # Sign of the first phase.
    # For intracellular/current injection tests, +1 is usually depolarizing.
    firstPhaseSign: float = 1.0


# =============================================================================
# GENERAL HELPERS
# =============================================================================

def uniqueSorted(values):
    """
    Return unique integer values in ascending compartment-index order.
    """

    return sorted(set(int(value) for value in values))


def vectorToNumpy(vec):
    """
    Convert a NEURON h.Vector to a standalone NumPy float array.

    Avoid Vector.as_numpy() because some Windows/NEURON builds expose it
    but raise a runtime HocObject error when called.
    """

    if hasattr(vec, "to_python"):
        try:
            return np.array(vec.to_python(), dtype=float)
        except Exception:
            pass

    try:
        n = int(vec.size())
        out = np.empty(n, dtype=float)

        for i in range(n):
            out[i] = float(vec.x[i])

        return out

    except Exception:
        return np.array(list(vec), dtype=float)


# =============================================================================
# BASIC SITE SELECTION HELPERS
# =============================================================================

def findReferenceFiberRecord(fiberRecords):
    """
    Prefer a fiber with node indexing as the spatial reference.

    In the current model comparison, this should be the Bellinger A-fiber.
    If no fiber exposes node indexing, fall back to the first fiber.
    """

    for record in fiberRecords:
        if utils.hasNodeIndexing(record.fiber):
            return record

    if len(fiberRecords) == 0:
        raise ValueError("No fiber records were supplied.")

    return fiberRecords[0]


def getCompBounds(fiber, compIdx):
    """
    Return compartment x-bounds in um.
    """

    compIdx = int(compIdx)

    return (
        float(fiber.x0_comp.x[compIdx]),
        float(fiber.x1_comp.x[compIdx]),
    )


def getCompCenter(fiber, compIdx):
    """
    Return compartment center x-position in um.
    """

    x0, x1 = getCompBounds(fiber, compIdx)

    return 0.5 * (x0 + x1)


def getCompIndicesOverlappingXRange(fiber, xStart, xEnd):
    """
    Return all compartment indices whose [x0, x1] interval overlaps
    the requested x-range.

    Output is naturally ordered by compartment index because the fiber is
    scanned from comp 0 to N_comps - 1.
    """

    xLo = min(float(xStart), float(xEnd))
    xHi = max(float(xStart), float(xEnd))

    compIdxs = []

    for compIdx in range(int(fiber.N_comps)):
        x0, x1 = getCompBounds(fiber, compIdx)

        if x1 >= xLo and x0 <= xHi:
            compIdxs.append(compIdx)

    return compIdxs


def getCompIndicesOverlappingXRanges(fiber, xRanges):
    """
    Return all compartment indices that overlap any x-range in xRanges.

    xRanges format:
        [(xStart0, xEnd0), (xStart1, xEnd1), ...]

    Output is sorted by compartment index.
    """

    compIdxs = []

    for xStart, xEnd in xRanges:
        compIdxs.extend(
            getCompIndicesOverlappingXRange(
                fiber=fiber,
                xStart=xStart,
                xEnd=xEnd,
            )
        )

    return uniqueSorted(compIdxs)


def getNextNodeIndexTowardMiddle(fiber, injectedNodeIdx):
    """
    For short-pulse use, injectedNodeIdx is often near one end of the A-fiber.
    This chooses the adjacent node toward the middle of the fiber.
    """

    injectedNodeIdx = int(injectedNodeIdx)
    middleNodeIdx = utils.getMiddleNodeIndex(fiber)

    if injectedNodeIdx < middleNodeIdx:
        return injectedNodeIdx + 1

    if injectedNodeIdx > middleNodeIdx:
        return injectedNodeIdx - 1

    # If injection is exactly at the middle, choose the next node to the right
    # unless that would exceed the fiber.
    if injectedNodeIdx < int(fiber.N_nodes) - 1:
        return injectedNodeIdx + 1

    return injectedNodeIdx - 1


# =============================================================================
# MIDDLE-RIGHT NODE SELECTION FOR CHECKPOINTED RUNS
# =============================================================================

def makeMiddleRightReferenceSelection(fiberRecords, nRightNodes=5):
    """
    Build the A-fiber reference selection used by checkpointed runs.

    Reference A-fiber selected nodes:
        middle node
        next nRightNodes nodes to the right

    Reference A-fiber inter-node region:
        all ordered compartments from middle node through the next node to
        the right.

    Returns a dictionary containing:
        referenceRecord
        referenceFiber
        selectedNodeIdxs
        selectedNodeCompIdxs
        selectedNodeXCenters
        interNodeCompIdxs
        interNodeXRange
        selectedNodeXRanges
    """

    referenceRecord = findReferenceFiberRecord(fiberRecords)
    referenceFiber = referenceRecord.fiber

    if not utils.hasNodeIndexing(referenceFiber):
        raise RuntimeError(
            "makeMiddleRightReferenceSelection requires a reference fiber "
            "with node indexing."
        )

    nNodes = int(referenceFiber.N_nodes)
    middleNodeIdx = utils.getMiddleNodeIndex(referenceFiber)

    firstNodeIdx = middleNodeIdx
    lastNodeIdx = min(middleNodeIdx + int(nRightNodes), nNodes - 1)

    selectedNodeIdxs = list(range(firstNodeIdx, lastNodeIdx + 1))

    if len(selectedNodeIdxs) < 2:
        raise RuntimeError(
            "Need at least the middle node and one node to the right."
        )

    selectedNodeCompIdxs = [
        utils.getNodeCompIndex(referenceFiber, nodeIdx)
        for nodeIdx in selectedNodeIdxs
    ]

    middleNodeCompIdx = selectedNodeCompIdxs[0]
    nextNodeCompIdx = selectedNodeCompIdxs[1]

    interNodeStartCompIdx = min(middleNodeCompIdx, nextNodeCompIdx)
    interNodeEndCompIdx = max(middleNodeCompIdx, nextNodeCompIdx)

    interNodeCompIdxs = list(
        range(interNodeStartCompIdx, interNodeEndCompIdx + 1)
    )

    interNodeX0, _ = getCompBounds(referenceFiber, interNodeStartCompIdx)
    _, interNodeX1 = getCompBounds(referenceFiber, interNodeEndCompIdx)

    selectedNodeXCenters = [
        getCompCenter(referenceFiber, compIdx)
        for compIdx in selectedNodeCompIdxs
    ]

    selectedNodeXRanges = [
        getCompBounds(referenceFiber, compIdx)
        for compIdx in selectedNodeCompIdxs
    ]

    return {
        "referenceRecord": referenceRecord,
        "referenceFiber": referenceFiber,

        "middleNodeIdx": int(middleNodeIdx),
        "selectedNodeIdxs": [int(x) for x in selectedNodeIdxs],
        "selectedNodeCompIdxs": [int(x) for x in selectedNodeCompIdxs],
        "selectedNodeXCenters": [float(x) for x in selectedNodeXCenters],
        "selectedNodeXRanges": selectedNodeXRanges,

        "interNodeCompIdxs": [int(x) for x in interNodeCompIdxs],
        "interNodeXRange": (float(interNodeX0), float(interNodeX1)),
    }


def makeRepetitivePulseMonitorConfig(fiberRecords, injectedNodeIdx=1):
    """
    Monitor config for checkpointed repetitive-pulse simulations.

    Reference A-fiber:
        - injected node
        - mirrored recording node
        - middle node
        - next node to the right of middle
        - all compartments from middle node through middle + 1 node

    Other fibers, e.g. C-fiber:
        - nearest compartment to injected node x-location
        - nearest compartment to mirrored recording node x-location
        - nearest compartment to middle node x-location

    Returns:
        {
            instanceLabel: [compIdx0, compIdx1, ...],
            ...
        }

    Compartment IDs are sorted ascending for each fiber.
    """

    referenceRecord = findReferenceFiberRecord(fiberRecords)
    referenceFiber = referenceRecord.fiber

    if not utils.hasNodeIndexing(referenceFiber):
        raise RuntimeError(
            "makeRepetitivePulseMonitorConfig requires a reference fiber "
            "with node indexing."
        )

    nNodes = int(referenceFiber.N_nodes)

    injectedNodeIdx = int(injectedNodeIdx)
    middleNodeIdx = utils.getMiddleNodeIndex(referenceFiber)
    mirroredNodeIdx = utils.getMirroredNodeIndex(referenceFiber, injectedNodeIdx)

    if middleNodeIdx >= nNodes - 1:
        raise RuntimeError(
            "Middle node is the final node, so middle + 1 does not exist."
        )

    nextMiddleNodeIdx = middleNodeIdx + 1

    injectedCompIdx = utils.getNodeCompIndex(referenceFiber, injectedNodeIdx)
    mirroredCompIdx = utils.getNodeCompIndex(referenceFiber, mirroredNodeIdx)
    middleCompIdx = utils.getNodeCompIndex(referenceFiber, middleNodeIdx)
    nextMiddleCompIdx = utils.getNodeCompIndex(referenceFiber, nextMiddleNodeIdx)

    interNodeStartCompIdx = min(middleCompIdx, nextMiddleCompIdx)
    interNodeEndCompIdx = max(middleCompIdx, nextMiddleCompIdx)

    interNodeCompIdxs = list(
        range(interNodeStartCompIdx, interNodeEndCompIdx + 1)
    )

    referenceCompIdxs = uniqueSorted(
        [
            injectedCompIdx,
            mirroredCompIdx,
            middleCompIdx,
            nextMiddleCompIdx,
        ]
        + interNodeCompIdxs
    )

    injectedX = utils.getFiberCompartmentCenter(referenceFiber, injectedCompIdx)
    mirroredX = utils.getFiberCompartmentCenter(referenceFiber, mirroredCompIdx)
    middleX = utils.getFiberCompartmentCenter(referenceFiber, middleCompIdx)

    comparableXCenters = [
        injectedX,
        middleX,
        mirroredX,
    ]

    monitorConfig = {}

    for record in fiberRecords:
        fiber = record.fiber

        if record is referenceRecord:
            compIdxs = referenceCompIdxs
        else:
            compIdxs = [
                utils.findCompartmentIdxNearX(fiber, xCenter)
                for xCenter in comparableXCenters
            ]

            compIdxs = uniqueSorted(compIdxs)

        monitorConfig[record.instanceLabel] = compIdxs

    return monitorConfig


def makeDcMonitorConfig(fiberRecords, nRightNodes=5):
    """
    Monitor config for checkpointed DC simulations.

    Reference A-fiber:
        - middle node
        - next nRightNodes nodes to the right
        - all compartments from middle node through next node to the right

    Other fibers, e.g. C-fiber:
        - all compartments overlapping the middle-to-next-node A-fiber region
        - all compartments overlapping the selected A-fiber node intervals

    Returns:
        {
            instanceLabel: [compIdx0, compIdx1, ...],
            ...
        }

    Compartment IDs are sorted ascending for each fiber.
    """

    selection = makeMiddleRightReferenceSelection(
        fiberRecords=fiberRecords,
        nRightNodes=nRightNodes,
    )

    referenceRecord = selection["referenceRecord"]
    referenceCompIdxs = uniqueSorted(
        selection["interNodeCompIdxs"] +
        selection["selectedNodeCompIdxs"]
    )

    referenceXRanges = [
        selection["interNodeXRange"],
        *selection["selectedNodeXRanges"],
    ]

    monitorConfig = {}

    for record in fiberRecords:
        fiber = record.fiber

        if record is referenceRecord:
            compIdxs = referenceCompIdxs
        else:
            compIdxs = getCompIndicesOverlappingXRanges(
                fiber=fiber,
                xRanges=referenceXRanges,
            )

        monitorConfig[record.instanceLabel] = uniqueSorted(compIdxs)

    return monitorConfig


def printMonitorConfigSummary(fiberRecords, monitorConfig, title="Monitor config"):
    """
    Print a compact summary of selected checkpoint compartments.
    """

    print(title, flush=True)

    for record in fiberRecords:
        label = record.instanceLabel
        compIdxs = monitorConfig.get(label, [])

        if len(compIdxs) == 0:
            print(f"  {label}: 0 compartments", flush=True)
            continue

        print(
            f"  {label}: {len(compIdxs)} compartments, "
            f"first = {compIdxs[0]}, last = {compIdxs[-1]}",
            flush=True,
        )


# =============================================================================
# SHORT-PULSE SITE SELECTION
# =============================================================================

def makeComparablePulseSiteMap(fiberRecords, injectedNodeIdx):
    """
    Build comparable short-pulse stimulation and recording locations.

    For the reference fiber with node indexing:
        injection = injected node
        next node = adjacent node toward the middle
        middle    = middle node
        recording = injected node mirrored across the middle
        shortPulseRegionCompIdxs = all ordered compartments from injected node
                                   through the next node

    For fibers without node indexing:
        injection/middle/recording are nearest compartments by x location.
        shortPulseRegionCompIdxs are compartments overlapping the same
        reference x-region.
    """

    referenceRecord = findReferenceFiberRecord(fiberRecords)
    referenceFiber = referenceRecord.fiber

    if utils.hasNodeIndexing(referenceFiber):
        injNodeIdx = int(injectedNodeIdx)
        injComp = utils.getNodeCompIndex(referenceFiber, injNodeIdx)

        nextNodeIdx = getNextNodeIndexTowardMiddle(referenceFiber, injNodeIdx)
        nextNodeComp = utils.getNodeCompIndex(referenceFiber, nextNodeIdx)

        midNode = utils.getMiddleNodeIndex(referenceFiber)
        midComp = utils.getNodeCompIndex(referenceFiber, midNode)

        recNode = utils.getMirroredNodeIndex(referenceFiber, injNodeIdx)
        recComp = utils.getNodeCompIndex(referenceFiber, recNode)

    else:
        injNodeIdx = None
        nextNodeIdx = None

        injComp = int(injectedNodeIdx)
        nextNodeComp = min(injComp + 1, int(referenceFiber.N_comps) - 1)

        midComp = utils.getMiddleCompIndex(referenceFiber)
        recComp = int(referenceFiber.N_comps) - 1 - injComp

    regionStartComp = min(injComp, nextNodeComp)
    regionEndComp = max(injComp, nextNodeComp)

    referenceRegionCompIdxs = list(range(regionStartComp, regionEndComp + 1))

    x0A, _ = getCompBounds(referenceFiber, regionStartComp)
    _, x1A = getCompBounds(referenceFiber, regionEndComp)

    regionXStart = float(x0A)
    regionXEnd = float(x1A)

    injX = utils.getFiberCompartmentCenter(referenceFiber, injComp)
    midX = utils.getFiberCompartmentCenter(referenceFiber, midComp)
    recX = utils.getFiberCompartmentCenter(referenceFiber, recComp)

    siteMap = {}

    for record in fiberRecords:
        fiber = record.fiber

        if record is referenceRecord:
            fiberInjComp = injComp
            fiberMidComp = midComp
            fiberRecComp = recComp
            fiberRegionCompIdxs = referenceRegionCompIdxs
        else:
            fiberInjComp = utils.findCompartmentIdxNearX(fiber, injX)
            fiberMidComp = utils.findCompartmentIdxNearX(fiber, midX)
            fiberRecComp = utils.findCompartmentIdxNearX(fiber, recX)

            fiberRegionCompIdxs = getCompIndicesOverlappingXRange(
                fiber=fiber,
                xStart=regionXStart,
                xEnd=regionXEnd,
            )

        siteMap[record.instanceLabel] = {
            "injectedCompIdx": int(fiberInjComp),
            "middleCompIdx": int(fiberMidComp),
            "recordingCompIdx": int(fiberRecComp),

            "shortPulseRegionCompIdxs": [int(x) for x in fiberRegionCompIdxs],

            "referenceRegionXStart": float(regionXStart),
            "referenceRegionXEnd": float(regionXEnd),

            "injectedX": utils.getFiberCompartmentCenter(fiber, fiberInjComp),
            "middleX": utils.getFiberCompartmentCenter(fiber, fiberMidComp),
            "recordingX": utils.getFiberCompartmentCenter(fiber, fiberRecComp),
        }

        if record is referenceRecord and utils.hasNodeIndexing(fiber):
            siteMap[record.instanceLabel]["injectedNodeIdx"] = int(injNodeIdx)
            siteMap[record.instanceLabel]["nextNodeIdx"] = int(nextNodeIdx)
            siteMap[record.instanceLabel]["nextNodeCompIdx"] = int(nextNodeComp)

    return siteMap


# =============================================================================
# PULSE STIMULATION
# =============================================================================

def makePulseOnsetTimes(pulseOptions, runT):
    if runT <= pulseOptions.delay:
        return []

    nPulses = math.floor((runT - pulseOptions.delay) / pulseOptions.per) + 1

    return [
        pulseOptions.delay + i * pulseOptions.per
        for i in range(nPulses)
        if pulseOptions.delay + i * pulseOptions.per <= runT + 1e-12
    ]


def getNumPulses(pulseOptions, runT):
    return len(makePulseOnsetTimes(pulseOptions, runT))


def makeMonophasicPulseStim(seg, pulseOptions, runT):
    """
    Add a single-phase Ipulse2 point process to one segment.

    The sign is controlled by pulseOptions.firstPhaseSign.
    """

    numPulses = getNumPulses(pulseOptions, runT)

    stim = h.Ipulse2(seg)
    setattr(stim, "del", pulseOptions.delay)
    stim.per = pulseOptions.per
    stim.dur = pulseOptions.dur
    stim.num = numPulses
    stim.amp = pulseOptions.firstPhaseSign * pulseOptions.amp

    return [stim]


def makeBiphasicPulseStim(seg, pulseOptions, runT):
    """
    Add biphasic Ipulse2 point processes to one segment.

    first phase:
        firstPhaseSign * amp

    second phase:
        -firstPhaseSign * amp
    """

    numPulses = getNumPulses(pulseOptions, runT)

    firstPhase = h.Ipulse2(seg)
    setattr(firstPhase, "del", pulseOptions.delay)
    firstPhase.per = pulseOptions.per
    firstPhase.dur = pulseOptions.dur
    firstPhase.num = numPulses
    firstPhase.amp = pulseOptions.firstPhaseSign * pulseOptions.amp

    secondPhase = h.Ipulse2(seg)
    setattr(secondPhase, "del", pulseOptions.delay + pulseOptions.dur + pulseOptions.ipi)
    secondPhase.per = pulseOptions.per
    secondPhase.dur = pulseOptions.dur
    secondPhase.num = numPulses
    secondPhase.amp = -pulseOptions.firstPhaseSign * pulseOptions.amp

    return [firstPhase, secondPhase]


def makePulseStim(seg, pulseOptions, runT):
    """
    Dispatch to monophasic or biphasic pulse setup.
    """

    pulseType = pulseOptions.pulseType.lower()

    if pulseType == "monophasic":
        return makeMonophasicPulseStim(
            seg=seg,
            pulseOptions=pulseOptions,
            runT=runT,
        )

    if pulseType == "biphasic":
        return makeBiphasicPulseStim(
            seg=seg,
            pulseOptions=pulseOptions,
            runT=runT,
        )

    raise ValueError(
        f"Unknown pulseOptions.pulseType: {pulseOptions.pulseType!r}. "
        "Use 'monophasic' or 'biphasic'."
    )


def getPulseOptionsForFiberRecord(
    record,
    pulseOptions,
    pulseAmpByInstanceLabel=None,
    pulseAmpByModelKey=None,
):
    """
    Return a pulse-options object for one fiber.

    Amplitude priority:
        1. pulseAmpByInstanceLabel[record.instanceLabel]
        2. pulseAmpByModelKey[(record.authorName, record.fiberTypeLabel)]
        3. pulseOptions.amp
    """

    amp = None

    if pulseAmpByInstanceLabel is not None:
        if record.instanceLabel in pulseAmpByInstanceLabel:
            amp = pulseAmpByInstanceLabel[record.instanceLabel]

    if amp is None and pulseAmpByModelKey is not None:
        key = (record.authorName, record.fiberTypeLabel)
        if key in pulseAmpByModelKey:
            amp = pulseAmpByModelKey[key]

    if amp is None:
        return pulseOptions

    return replace(pulseOptions, amp=float(amp))


def setupPulseStimulationForFibers(
    fiberRecords,
    siteMap,
    pulseOptions,
    pulseRunT,
    pulseAmpByInstanceLabel=None,
    pulseAmpByModelKey=None,
):
    """
    Place pulse stimulation at each fiber's selected injected compartment.

    Different pulse amplitudes can be supplied per instance label or per
    (authorName, fiberTypeLabel) model key.
    """

    stims = []

    for record in fiberRecords:
        fiber = record.fiber
        compIdx = siteMap[record.instanceLabel]["injectedCompIdx"]
        seg = utils.getCompSegment(fiber, compIdx, 0.5)

        recordPulseOptions = getPulseOptionsForFiberRecord(
            record=record,
            pulseOptions=pulseOptions,
            pulseAmpByInstanceLabel=pulseAmpByInstanceLabel,
            pulseAmpByModelKey=pulseAmpByModelKey,
        )

        stims.extend(
            makePulseStim(
                seg=seg,
                pulseOptions=recordPulseOptions,
                runT=pulseRunT,
            )
        )

    return stims


def disablePulseStims(stims):
    """
    Disable pulse point processes without deleting them.
    """

    for stim in stims:
        stim.num = 0
        stim.amp = 0.0


def makePeriodicCheckpointEndTimes(runStartT, runEndT, checkpointPeriod):
    """
    Make checkpoint end times on a fixed period grid.

    Example:
        runStartT = 0, runEndT = 1000, checkpointPeriod = 500
            -> [500, 1000]

        runStartT = 1000, runEndT = 2000, checkpointPeriod = 500
            -> [1500, 2000]
    """

    runStartT = float(runStartT)
    runEndT = float(runEndT)
    checkpointPeriod = float(checkpointPeriod)

    if runEndT <= runStartT:
        raise ValueError("runEndT must be greater than runStartT")

    if checkpointPeriod <= 0:
        raise ValueError("checkpointPeriod must be > 0")

    endTimes = []
    t = runStartT + checkpointPeriod

    while t < runEndT - 1e-12:
        endTimes.append(float(t))
        t += checkpointPeriod

    if len(endTimes) == 0 or abs(endTimes[-1] - runEndT) > 1e-12:
        endTimes.append(float(runEndT))

    return uniqueSortedTimes(endTimes)


def makePulseCheckpointEndTimes(pulseOnsets, runT, denseAfterMs=0.0):
    """
    Make checkpoint end times for repetitive-pulse runs.

    By default, checkpoint at each pulse onset and final run time.

    If denseAfterMs > 0, checkpoint at:
        pulse onset + denseAfterMs

    This avoids ending a checkpoint exactly at a stimulus discontinuity.
    """

    endTimes = []

    for onset in pulseOnsets:
        checkpointEnd = float(onset) + float(denseAfterMs)

        if checkpointEnd > 0.0 and checkpointEnd < float(runT):
            endTimes.append(checkpointEnd)

    if len(endTimes) == 0 or abs(endTimes[-1] - runT) > 1e-12:
        endTimes.append(float(runT))

    return uniqueSortedTimes(endTimes)

def uniqueSortedTimes(values, ndigits=12):
    """
    Return sorted unique time values while removing tiny floating-point noise.
    """

    return sorted(set(round(float(value), ndigits) for value in values))


# =============================================================================
# SHORT-PULSE RECORDING
# =============================================================================

# These are dynamic concentration variables rather than channel gates. They can
# be recorded separately by the checkpoint logger when desired, so exclude them
# from the automatically discovered short-pulse channel-state traces.
_NON_GATING_STATE_BASE_NAMES = {
    "nai", "nao",
    "ki", "ko",
    "cai", "cao",
    "cli", "clo",
}


def getShortPulseSelectedCompIdxs(sites):
    """
    Return the unique union of all short-pulse recording compartments.

    The existing Vm output keeps its named injected/middle/recording columns
    and its ordered region columns. Channel states are recorded once per
    physical compartment to avoid duplicate traces where those selections
    overlap.
    """

    return uniqueSorted(
        [
            sites["injectedCompIdx"],
            sites["middleCompIdx"],
            sites["recordingCompIdx"],
        ]
        + list(sites["shortPulseRegionCompIdxs"])
    )


def getDensityMechanismNames(seg):
    """
    Return the density mechanisms inserted in seg's section.

    Section.psection() is used instead of maintaining a model-specific channel
    list, allowing the recorder to work for both fibers and future channel
    additions.
    """

    densityMechs = seg.sec.psection().get("density_mechs", {})
    return sorted(str(name) for name in densityMechs.keys())


def stripMechanismSuffix(variableName, mechanismName):
    """
    Convert a HOC range-variable name such as m_nav1p8 to the local NMODL
    variable name m.
    """

    variableName = str(variableName)
    suffix = f"_{mechanismName}"

    if variableName.endswith(suffix):
        return variableName[:-len(suffix)]

    return variableName


def getMechanismStateVariables(mechanismName):
    """
    Return NMODL STATE variables for a density mechanism.

    Each item is:
        {
            "hocName": full HOC range-variable name,
            "baseName": local NMODL state name,
            "arraySize": number of elements,
        }

    MechanismStandard vartype=3 selects STATE variables.
    """

    mechanismName = str(mechanismName)
    standard = h.MechanismStandard(mechanismName, 3)
    nameRef = h.ref("")
    variables = []

    for stateIdx in range(int(standard.count())):
        arraySize = int(standard.name(nameRef, stateIdx))
        hocName = str(nameRef[0])
        baseName = stripMechanismSuffix(hocName, mechanismName)

        variables.append(
            {
                "hocName": hocName,
                "baseName": baseName,
                "arraySize": max(arraySize, 1),
            }
        )

    return variables


def getMechanismStateRef(
    seg,
    mechanismName,
    hocStateName,
    baseStateName,
    arrayIndex=None,
):
    """
    Resolve a pointer to one density-mechanism STATE variable.

    First try the segment-level HOC range-variable name, e.g.
    seg._ref_m_nav1p8. Then try the mechanism-local name, e.g.
    seg.nav1p8._ref_m. Both forms are supported by NEURON for scalar RANGE
    variables; the second form is also useful for array states.
    """

    segmentRefName = f"_ref_{hocStateName}"

    if hasattr(seg, segmentRefName):
        ref = getattr(seg, segmentRefName)

        if arrayIndex is None:
            return ref

        try:
            return ref[int(arrayIndex)]
        except Exception:
            pass

    if not hasattr(seg, mechanismName):
        raise RuntimeError(
            f"Segment {seg} reports density mechanism {mechanismName!r}, "
            "but its mechanism object is not accessible."
        )

    mechanism = getattr(seg, mechanismName)
    mechanismRefName = f"_ref_{baseStateName}"

    if hasattr(mechanism, mechanismRefName):
        ref = getattr(mechanism, mechanismRefName)

        if arrayIndex is None:
            return ref

        try:
            return ref[int(arrayIndex)]
        except Exception as exc:
            raise RuntimeError(
                f"Could not index STATE array {baseStateName!r} at index "
                f"{arrayIndex} in mechanism {mechanismName!r} at {seg}."
            ) from exc

    raise RuntimeError(
        f"Could not resolve a record pointer for STATE variable "
        f"{hocStateName!r} in mechanism {mechanismName!r} at {seg}."
    )


def makeSegmentChannelStateSpecs(seg):
    """
    Discover recordable channel-state variables at one segment.

    The recorder treats NMODL STATE variables as the channel's dynamic gating
    variables. Known ionic concentration state names are excluded. This
    includes conventional m/h/n gates and Markov-state occupancies without
    requiring model-specific hard-coded gate lists.

    Returns:
        [(mechanismName, stateLabel, stateRef), ...]
    """

    specs = []

    for mechanismName in getDensityMechanismNames(seg):
        for stateInfo in getMechanismStateVariables(mechanismName):
            hocStateName = stateInfo["hocName"]
            baseStateName = stateInfo["baseName"]
            arraySize = int(stateInfo["arraySize"])

            if baseStateName.lower() in _NON_GATING_STATE_BASE_NAMES:
                continue

            if arraySize == 1:
                stateRef = getMechanismStateRef(
                    seg=seg,
                    mechanismName=mechanismName,
                    hocStateName=hocStateName,
                    baseStateName=baseStateName,
                )

                specs.append(
                    (
                        mechanismName,
                        baseStateName,
                        stateRef,
                    )
                )
                continue

            for arrayIndex in range(arraySize):
                stateRef = getMechanismStateRef(
                    seg=seg,
                    mechanismName=mechanismName,
                    hocStateName=hocStateName,
                    baseStateName=baseStateName,
                    arrayIndex=arrayIndex,
                )

                specs.append(
                    (
                        mechanismName,
                        f"{baseStateName}_{arrayIndex}",
                        stateRef,
                    )
                )

    return specs


def appendRecorder(recs, colName, ref, sampleDt):
    """
    Create and append one Vector.record trace.
    """

    vec = h.Vector()
    vec.record(ref, sampleDt)
    recs.append((colName, vec))


def setupShortPulseRecorders(fiberRecords, siteMap, sampleDt):
    """
    Record Vm and channel gating/state variables for the short-pulse run.

    Vm columns preserve the previous output structure:
        - injected compartment
        - middle compartment
        - recording compartment
        - all compartments in the short-pulse region

    Channel states are automatically discovered from every inserted density
    mechanism using MechanismStandard(..., vartype=3), and are recorded once
    for every unique compartment in the union of those selections.

    This is dense sampling:
        sampleDt = h.dt * options.denseDtScaler
    """

    sampleDt = float(sampleDt)

    tVec = h.Vector()
    tVec.record(h._ref_t, sampleDt)

    recs = []

    print("\nShort-pulse channel-state recorder discovery:")

    for record in fiberRecords:
        fiber = record.fiber
        label = utils.sanitizeLabel(record.instanceLabel)
        sites = siteMap[record.instanceLabel]

        namedSites = [
            ("injected", int(sites["injectedCompIdx"])),
            ("middle", int(sites["middleCompIdx"])),
            ("recording", int(sites["recordingCompIdx"])),
        ]

        # Preserve the existing named Vm columns.
        for siteName, compIdx in namedSites:
            seg = utils.getCompSegment(fiber, compIdx, 0.5)
            colName = f"{label}_{siteName}_comp{compIdx}_Vm_mV"
            appendRecorder(recs, colName, seg._ref_v, sampleDt)

        # Preserve the existing ordered region Vm columns.
        for compIdx in sites["shortPulseRegionCompIdxs"]:
            compIdx = int(compIdx)
            seg = utils.getCompSegment(fiber, compIdx, 0.5)
            colName = f"{label}_region_comp{compIdx}_Vm_mV"
            appendRecorder(recs, colName, seg._ref_v, sampleDt)

        selectedCompIdxs = getShortPulseSelectedCompIdxs(sites)
        numStateTraces = 0
        stateNamesByMechanism = {}

        # Record each mechanism state once per physical compartment, even when
        # a compartment appears in more than one named/region selection.
        for compIdx in selectedCompIdxs:
            seg = utils.getCompSegment(fiber, compIdx, 0.5)

            for mechanismName, stateLabel, stateRef in makeSegmentChannelStateSpecs(seg):
                cleanMechanism = utils.sanitizeLabel(mechanismName)
                cleanState = utils.sanitizeLabel(stateLabel)

                colName = (
                    f"{label}_comp{compIdx}_"
                    f"{cleanMechanism}_{cleanState}_state"
                )

                appendRecorder(recs, colName, stateRef, sampleDt)
                numStateTraces += 1

                stateNamesByMechanism.setdefault(mechanismName, set()).add(stateLabel)

        print(
            f"  {record.instanceLabel}: {len(selectedCompIdxs)} unique "
            f"compartments, {numStateTraces} channel-state traces"
        )

        for mechanismName in sorted(stateNamesByMechanism):
            stateNames = ", ".join(sorted(stateNamesByMechanism[mechanismName]))
            print(f"    {mechanismName}: {stateNames}")

    return tVec, recs


def writeShortPulseOutput(outDir, tVec, recs, siteMap, fiberRecords):
    """
    Write short-pulse Vm and channel-state traces plus recording-site maps.

    The historical filename short_pulse_vm.csv is retained for compatibility;
    it now contains both Vm columns and automatically discovered channel-state
    columns.
    """

    outDir = Path(outDir)
    outDir.mkdir(parents=True, exist_ok=True)

    t = vectorToNumpy(tVec)
    columns = [("t_ms", t)]

    for colName, vec in recs:
        columns.append((colName, vectorToNumpy(vec)))

    nRows = len(t)

    for colName, arr in columns:
        if len(arr) != nRows:
            raise RuntimeError(
                f"Column {colName} has length {len(arr)}, expected {nRows}."
            )

    csvPath = outDir / "short_pulse_vm.csv"

    with open(csvPath, "w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)
        writer.writerow([name for name, _ in columns])

        for i in range(nRows):
            writer.writerow([arr[i] for _, arr in columns])

    sitePath = outDir / "short_pulse_sites.csv"

    with open(sitePath, "w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)

        writer.writerow(
            [
                "fiber",
                "injectedCompIdx",
                "middleCompIdx",
                "recordingCompIdx",
                "injectedX_um",
                "middleX_um",
                "recordingX_um",
                "referenceRegionXStart_um",
                "referenceRegionXEnd_um",
            ]
        )

        for label, sites in siteMap.items():
            writer.writerow(
                [
                    label,
                    sites["injectedCompIdx"],
                    sites["middleCompIdx"],
                    sites["recordingCompIdx"],
                    sites["injectedX"],
                    sites["middleX"],
                    sites["recordingX"],
                    sites["referenceRegionXStart"],
                    sites["referenceRegionXEnd"],
                ]
            )

    recordByLabel = {
        record.instanceLabel: record
        for record in fiberRecords
    }

    regionPath = outDir / "short_pulse_region_sites.csv"

    with open(regionPath, "w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)

        writer.writerow(
            [
                "fiber",
                "regionOrder",
                "compIdx",
                "x0_um",
                "x1_um",
                "xc_um",
            ]
        )

        for label, sites in siteMap.items():
            fiber = recordByLabel[label].fiber

            for regionOrder, compIdx in enumerate(sites["shortPulseRegionCompIdxs"]):
                x0, x1 = getCompBounds(fiber, compIdx)
                xc = 0.5 * (x0 + x1)

                writer.writerow(
                    [
                        label,
                        regionOrder,
                        compIdx,
                        x0,
                        x1,
                        xc,
                    ]
                )

    print(f"Short pulse Vm and channel-state output saved: {csvPath}")
    print(f"Short pulse site summary saved: {sitePath}")
    print(f"Short pulse region site map saved: {regionPath}")


# =============================================================================
# SHORT-DC FULL-COMPARTMENT HDF5 RECORDING
# =============================================================================

_SHORT_DC_POTENTIAL_SCALARS = [
    {
        "ref_base_name": "v",
        "dataset_name": "v_mV",
        "unit": "mV",
        "category": "potential",
        "description": "intracellular membrane potential variable v",
    },
    {
        "ref_base_name": "e_extracellular",
        "dataset_name": "e_extracellular_mV",
        "unit": "mV",
        "category": "potential",
        "description": "extracellular potential assigned to the segment",
    },
    {
        "ref_base_name": "ena",
        "dataset_name": "ena_mV",
        "unit": "mV",
        "category": "nernst_potential",
        "description": "sodium reversal/Nernst potential",
    },
    {
        "ref_base_name": "ek",
        "dataset_name": "ek_mV",
        "unit": "mV",
        "category": "nernst_potential",
        "description": "potassium reversal/Nernst potential",
    },
]

_SHORT_DC_CONCENTRATIONS = [
    {
        "ref_base_name": "nai",
        "dataset_name": "nai_mM",
        "unit": "mM",
        "category": "concentration",
        "description": "intracellular sodium concentration",
    },
    {
        "ref_base_name": "nao",
        "dataset_name": "nao_mM",
        "unit": "mM",
        "category": "concentration",
        "description": "outer/periaxonal sodium concentration",
    },
    {
        "ref_base_name": "ki",
        "dataset_name": "ki_mM",
        "unit": "mM",
        "category": "concentration",
        "description": "intracellular potassium concentration",
    },
    {
        "ref_base_name": "ko",
        "dataset_name": "ko_mM",
        "unit": "mM",
        "category": "concentration",
        "description": "outer/periaxonal potassium concentration",
    },
]

# Explicit current-density variables to record during shortDc.
# These are NEURON-computed mA/cm2 values read directly from the mechanism
# variables, so MATLAB does not need to reconstruct channel equations or the
# Tigerholm leak-balance step. Missing variables are skipped automatically.
_SHORT_DC_CURRENT_DENSITIES = [
    # Total ion currents seen by the ion mechanisms.
    {"ref_base_name": "ina", "dataset_name": "ina_total", "mechanism": "na_ion", "ion": "na", "description": "total sodium current density summed by NEURON"},
    {"ref_base_name": "ik",  "dataset_name": "ik_total",  "mechanism": "k_ion",  "ion": "k",  "description": "total potassium current density summed by NEURON"},
    {"ref_base_name": "ica", "dataset_name": "ica_total", "mechanism": "ca_ion", "ion": "ca", "description": "total calcium current density summed by NEURON, if present"},

    # Bellinger2 A-fiber mechanisms.
    {"ref_base_name": "ina_bellinger2Axnode",   "dataset_name": "axnode_ina",   "mechanism": "bellinger2Axnode", "ion": "na"},
    {"ref_base_name": "ina_f_bellinger2Axnode", "dataset_name": "axnode_ina_f", "mechanism": "bellinger2Axnode", "ion": "na"},
    {"ref_base_name": "ina_p_bellinger2Axnode", "dataset_name": "axnode_ina_p", "mechanism": "bellinger2Axnode", "ion": "na"},
    {"ref_base_name": "ina_l_bellinger2Axnode", "dataset_name": "axnode_ina_l", "mechanism": "bellinger2Axnode", "ion": "na"},
    {"ref_base_name": "ik_bellinger2Axnode",    "dataset_name": "axnode_ik",    "mechanism": "bellinger2Axnode", "ion": "k"},
    {"ref_base_name": "ik_s_bellinger2Axnode",  "dataset_name": "axnode_ik_s",  "mechanism": "bellinger2Axnode", "ion": "k"},
    {"ref_base_name": "ik_l_bellinger2Axnode",  "dataset_name": "axnode_ik_l",  "mechanism": "bellinger2Axnode", "ion": "k"},

    {"ref_base_name": "ik_bellinger2Kf", "dataset_name": "kf_ik", "mechanism": "bellinger2Kf", "ion": "k"},

    {"ref_base_name": "ina_bellinger2Leak", "dataset_name": "leak_ina", "mechanism": "bellinger2Leak", "ion": "na"},
    {"ref_base_name": "ik_bellinger2Leak",  "dataset_name": "leak_ik",  "mechanism": "bellinger2Leak", "ion": "k"},

    {"ref_base_name": "ina_bellinger2Nakpump", "dataset_name": "nakpump_ina", "mechanism": "bellinger2Nakpump", "ion": "na"},
    {"ref_base_name": "ik_bellinger2Nakpump",  "dataset_name": "nakpump_ik",  "mechanism": "bellinger2Nakpump", "ion": "k"},
    {"ref_base_name": "ink_bellinger2Nakpump", "dataset_name": "nakpump_ink", "mechanism": "bellinger2Nakpump", "ion": "na_k", "description": "Bellinger2 pump base current density ink"},

    # Tigerholm2 C-fiber mechanisms.
    {"ref_base_name": "ina_tigerholmNattxs", "dataset_name": "nattxs_ina", "mechanism": "tigerholmNattxs", "ion": "na"},
    {"ref_base_name": "ina_tigerholmNav1p8", "dataset_name": "nav18_ina",  "mechanism": "tigerholmNav1p8", "ion": "na"},
    {"ref_base_name": "ina_tigerholmNav1p9", "dataset_name": "nav19_ina",  "mechanism": "tigerholmNav1p9", "ion": "na"},

    {"ref_base_name": "ik_tigerholmKs",  "dataset_name": "ks_ik",  "mechanism": "tigerholmKs",  "ion": "k"},
    {"ref_base_name": "ik_tigerholmKf",  "dataset_name": "kf_ik",  "mechanism": "tigerholmKf",  "ion": "k"},
    {"ref_base_name": "ik_tigerholmKdr", "dataset_name": "kdr_ik", "mechanism": "tigerholmKdr", "ion": "k"},
    {"ref_base_name": "ik_tigerholmKna", "dataset_name": "kna_ik", "mechanism": "tigerholmKna", "ion": "k"},

    {"ref_base_name": "ina_tigerholmH", "dataset_name": "h_ina", "mechanism": "tigerholmH", "ion": "na"},
    {"ref_base_name": "ik_tigerholmH",  "dataset_name": "h_ik",  "mechanism": "tigerholmH", "ion": "k"},

    {"ref_base_name": "ina_tigerholmNakpump", "dataset_name": "nakpump_ina", "mechanism": "tigerholmNakpump", "ion": "na"},
    {"ref_base_name": "ik_tigerholmNakpump",  "dataset_name": "nakpump_ik",  "mechanism": "tigerholmNakpump", "ion": "k"},

    {"ref_base_name": "ina_tigerholmLeak", "dataset_name": "leak_ina", "mechanism": "tigerholmLeak", "ion": "na"},
    {"ref_base_name": "ik_tigerholmLeak",  "dataset_name": "leak_ik",  "mechanism": "tigerholmLeak", "ion": "k"},
    {"ref_base_name": "ica_tigerholmLeak", "dataset_name": "leak_ica", "mechanism": "tigerholmLeak", "ion": "ca"},

    {"ref_base_name": "ina_tigerholmExtrapump", "dataset_name": "extrapump_ina", "mechanism": "tigerholmExtrapump", "ion": "na"},
    {"ref_base_name": "ik_tigerholmExtrapump",  "dataset_name": "extrapump_ik",  "mechanism": "tigerholmExtrapump", "ion": "k"},
    {"ref_base_name": "pumpina_tigerholmExtrapump", "dataset_name": "extrapump_pumpina", "mechanism": "tigerholmExtrapump", "ion": "na"},
    {"ref_base_name": "pumpik_tigerholmExtrapump",  "dataset_name": "extrapump_pumpik",  "mechanism": "tigerholmExtrapump", "ion": "k"},
]

for _currentInfo in _SHORT_DC_CURRENT_DENSITIES:
    _currentInfo.setdefault("unit", "mA/cm2")
    _currentInfo.setdefault("category", "current_density")
    _currentInfo.setdefault("variable", _currentInfo["ref_base_name"])
    _currentInfo.setdefault("description", "NEURON-computed current density")


def requireH5py():
    try:
        import h5py  # noqa: F401
        return h5py
    except Exception as exc:
        raise RuntimeError(
            "shortDc HDF5 output requires h5py. In Anaconda, install with:\n"
            "    conda install h5py\n"
            "or with pip:\n"
            "    python -m pip install h5py"
        ) from exc


def readPointerValue(ref):
    """
    Read a scalar value from a NEURON pointer/reference object.
    """

    try:
        return float(ref[0])
    except Exception:
        return float(ref)


def isReadableHocRef(ref):
    try:
        _ = readPointerValue(ref)
        return True
    except Exception:
        return False


def sanitizeHdf5Token(text):
    token = utils.sanitizeLabel(text)
    if token == "":
        token = "unnamed"
    return token


def makeDatasetPathForSignal(fiberLabel, datasetName):
    return f"/fibers/{fiberLabel}/signals/{datasetName}/data"


def makeCompIdxPathForSignal(fiberLabel, datasetName):
    return f"/fibers/{fiberLabel}/signals/{datasetName}/comp_idx"


def makeDatasetPathForMechanism(fiberLabel, mechanismName, stateName):
    return f"/fibers/{fiberLabel}/mechanisms/{mechanismName}/{stateName}/data"


def makeCompIdxPathForMechanism(fiberLabel, mechanismName, stateName):
    return f"/fibers/{fiberLabel}/mechanisms/{mechanismName}/{stateName}/comp_idx"


def makeShortDcCompartmentMetadataRow(record, compIdx):
    fiber = record.fiber
    cleanFiber = utils.sanitizeLabel(record.instanceLabel)
    compIdx = int(compIdx)

    sec = utils.getCompSection(fiber, compIdx)
    seg = sec(0.5)
    x0, x1 = utils.getFiberCompartmentBounds(fiber, compIdx)
    xc = 0.5 * (x0 + x1)

    try:
        sectionType, sectionTypeIndex = utils.getSectionTypeAndIndex(sec)
    except Exception:
        sectionType, sectionTypeIndex = "unknown", -1

    row = {
        "fiber": cleanFiber,
        "author": str(record.authorName),
        "fiber_type": str(record.fiberTypeLabel),
        "comp_idx": compIdx,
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
    }

    try:
        row["diam_um"] = float(seg.diam)
    except Exception:
        row["diam_um"] = math.nan

    try:
        row["cm_uF_per_cm2"] = float(seg.cm)
    except Exception:
        row["cm_uF_per_cm2"] = math.nan

    return row


def _makeSignalSpec(fiberLabel, compIdx, seg, signalInfo):
    refBaseName = signalInfo["ref_base_name"]
    refName = f"_ref_{refBaseName}"

    if not hasattr(seg, refName):
        return None

    ref = getattr(seg, refName)

    if not isReadableHocRef(ref):
        return None

    datasetName = sanitizeHdf5Token(signalInfo["dataset_name"])

    return {
        "kind": "signal",
        "dataset_name": datasetName,
        "dataset_path": makeDatasetPathForSignal(fiberLabel, datasetName),
        "comp_idx_path": makeCompIdxPathForSignal(fiberLabel, datasetName),
        "comp_idx": int(compIdx),
        "ref": ref,
        "category": signalInfo["category"],
        "mechanism": signalInfo.get("mechanism", ""),
        "variable": signalInfo.get("variable", refBaseName),
        "state_label": signalInfo.get("state_label", ""),
        "array_index": signalInfo.get("array_index", ""),
        "unit": signalInfo["unit"],
        "description": signalInfo.get("description", ""),
    }


def _makeVextSpecs(fiberLabel, compIdx, seg, maxVextLayers=4):
    specs = []

    if not hasattr(seg, "_ref_vext"):
        return specs

    refObj = getattr(seg, "_ref_vext")

    for arrayIndex in range(int(maxVextLayers)):
        try:
            ref = refObj[arrayIndex]
        except Exception:
            if arrayIndex == 0 and isReadableHocRef(refObj):
                ref = refObj
            else:
                break

        if not isReadableHocRef(ref):
            if arrayIndex == 0:
                continue
            break

        datasetName = f"vext{int(arrayIndex)}_mV"

        specs.append(
            {
                "kind": "signal",
                "dataset_name": datasetName,
                "dataset_path": makeDatasetPathForSignal(fiberLabel, datasetName),
                "comp_idx_path": makeCompIdxPathForSignal(fiberLabel, datasetName),
                "comp_idx": int(compIdx),
                "ref": ref,
                "category": "potential",
                "mechanism": "",
                "variable": "vext",
                "state_label": "",
                "array_index": int(arrayIndex),
                "unit": "mV",
                "description": f"extracellular mechanism vext[{int(arrayIndex)}]",
            }
        )

    return specs


def _makeMechanismStateSpec(fiberLabel, compIdx, mechanismName, stateLabel, stateRef):
    if not isReadableHocRef(stateRef):
        return None

    cleanMechanism = sanitizeHdf5Token(mechanismName)
    cleanState = sanitizeHdf5Token(stateLabel)

    return {
        "kind": "mechanism_state",
        "dataset_name": f"{cleanMechanism}_{cleanState}",
        "dataset_path": makeDatasetPathForMechanism(
            fiberLabel=fiberLabel,
            mechanismName=cleanMechanism,
            stateName=cleanState,
        ),
        "comp_idx_path": makeCompIdxPathForMechanism(
            fiberLabel=fiberLabel,
            mechanismName=cleanMechanism,
            stateName=cleanState,
        ),
        "comp_idx": int(compIdx),
        "ref": stateRef,
        "category": "membrane_gating_state",
        "mechanism": str(mechanismName),
        "variable": str(stateLabel),
        "state_label": str(stateLabel),
        "array_index": "",
        "unit": "dimensionless_or_model_defined",
        "description": "NMODL STATE variable discovered with MechanismStandard(..., vartype=3)",
    }


def discoverShortDcHdf5Specs(fiberRecords, maxVextLayers=4):
    """
    Discover shortDc HDF5 datasets and pointer references.

    This intentionally records current densities directly from NEURON
    mechanism variables and does not record gating/STATE variables.

    Output:
        fiberSpecs: list of per-fiber dictionaries. Each contains:
            - record
            - fiber_label
            - compartment_rows
            - dataset_specs_by_path
            - catalog_rows

    Each dataset contains only the compartments where that variable exists. This
    avoids NaN padding across fibers and across compartment classes.
    """

    fiberSpecs = []

    print("\nShort-DC HDF5 recorder discovery:")

    for record in fiberRecords:
        fiber = record.fiber
        fiberLabel = utils.sanitizeLabel(record.instanceLabel)
        nComps = utils.getFiberNComps(fiber)

        compartmentRows = []
        flatSpecs = []
        nPotential = 0
        nConcentration = 0
        nCurrentDensity = 0

        for compIdx in range(int(nComps)):
            compIdx = int(compIdx)
            seg = utils.getCompSegment(fiber, compIdx, 0.5)
            compRow = makeShortDcCompartmentMetadataRow(record=record, compIdx=compIdx)
            compartmentRows.append(compRow)

            for signalInfo in _SHORT_DC_POTENTIAL_SCALARS:
                spec = _makeSignalSpec(
                    fiberLabel=fiberLabel,
                    compIdx=compIdx,
                    seg=seg,
                    signalInfo=signalInfo,
                )
                if spec is not None:
                    flatSpecs.append(spec)
                    nPotential += 1

            vextSpecs = _makeVextSpecs(
                fiberLabel=fiberLabel,
                compIdx=compIdx,
                seg=seg,
                maxVextLayers=maxVextLayers,
            )
            flatSpecs.extend(vextSpecs)
            nPotential += len(vextSpecs)

            for signalInfo in _SHORT_DC_CONCENTRATIONS:
                spec = _makeSignalSpec(
                    fiberLabel=fiberLabel,
                    compIdx=compIdx,
                    seg=seg,
                    signalInfo=signalInfo,
                )
                if spec is not None:
                    flatSpecs.append(spec)
                    nConcentration += 1

            for signalInfo in _SHORT_DC_CURRENT_DENSITIES:
                spec = _makeSignalSpec(
                    fiberLabel=fiberLabel,
                    compIdx=compIdx,
                    seg=seg,
                    signalInfo=signalInfo,
                )
                if spec is not None:
                    flatSpecs.append(spec)
                    nCurrentDensity += 1

        datasetSpecsByPath = {}

        for spec in flatSpecs:
            path = spec["dataset_path"]
            if path not in datasetSpecsByPath:
                datasetSpecsByPath[path] = {
                    "dataset_path": path,
                    "comp_idx_path": spec["comp_idx_path"],
                    "kind": spec["kind"],
                    "dataset_name": spec["dataset_name"],
                    "category": spec["category"],
                    "mechanism": spec["mechanism"],
                    "variable": spec["variable"],
                    "state_label": spec["state_label"],
                    "array_index": spec["array_index"],
                    "unit": spec["unit"],
                    "description": spec["description"],
                    "fiber": fiberLabel,
                    "author": str(record.authorName),
                    "fiber_type": str(record.fiberTypeLabel),
                    "comp_idxs": [],
                    "refs": [],
                }

            datasetSpecsByPath[path]["comp_idxs"].append(int(spec["comp_idx"]))
            datasetSpecsByPath[path]["refs"].append(spec["ref"])

        catalogRows = []
        for path in sorted(datasetSpecsByPath.keys()):
            ds = datasetSpecsByPath[path]
            catalogRows.append(
                {
                    "fiber": ds["fiber"],
                    "author": ds["author"],
                    "fiber_type": ds["fiber_type"],
                    "category": ds["category"],
                    "kind": ds["kind"],
                    "dataset_name": ds["dataset_name"],
                    "mechanism": ds["mechanism"],
                    "variable": ds["variable"],
                    "state_label": ds["state_label"],
                    "array_index": ds["array_index"],
                    "unit": ds["unit"],
                    "hdf5_data_path": ds["dataset_path"],
                    "hdf5_comp_idx_path": ds["comp_idx_path"],
                    "n_compartments_recorded": int(len(ds["comp_idxs"])),
                    "first_comp_idx": int(ds["comp_idxs"][0]) if len(ds["comp_idxs"]) else "",
                    "last_comp_idx": int(ds["comp_idxs"][-1]) if len(ds["comp_idxs"]) else "",
                    "description": ds["description"],
                }
            )

        print(
            f"  {record.instanceLabel}: {nComps} compartments, "
            f"{len(datasetSpecsByPath)} HDF5 datasets, "
            f"{nPotential} potential/Nernst refs, "
            f"{nConcentration} concentration refs, "
            f"{nCurrentDensity} current-density refs"
        )

        fiberSpecs.append(
            {
                "record": record,
                "fiber_label": fiberLabel,
                "compartment_rows": compartmentRows,
                "dataset_specs_by_path": datasetSpecsByPath,
                "catalog_rows": catalogRows,
            }
        )

    return fiberSpecs


def writeRowsCsv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    if len(rows) == 0:
        with open(path, "w", newline="", encoding="utf-8") as fp:
            fp.write("")
        return

    fieldnames = []
    for row in rows:
        for key in row.keys():
            if key not in fieldnames:
                fieldnames.append(key)

    with open(path, "w", newline="", encoding="utf-8") as fp:
        writer = csv.DictWriter(fp, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def makeShortDcTimeVector(runStartMs, runEndMs, sampleDt):
    runStartMs = float(runStartMs)
    runEndMs = float(runEndMs)
    sampleDt = float(sampleDt)

    if sampleDt <= 0:
        raise ValueError("sampleDt must be > 0")

    if runEndMs < runStartMs:
        raise ValueError("runEndMs must be >= runStartMs")

    nSteps = int(round((runEndMs - runStartMs) / sampleDt))
    times = runStartMs + sampleDt * np.arange(nSteps + 1, dtype=float)

    if len(times) == 0 or abs(times[-1] - runEndMs) > max(1e-9, 1e-6 * sampleDt):
        times = np.r_[times, runEndMs]

    return np.round(times, 12)


def createHdf5Dataset(h5, path, shape, dtype, chunkRows, compression, compressionLevel):
    path = str(path)
    parentPath = path.rsplit("/", 1)[0]
    if parentPath:
        h5.require_group(parentPath)

    nRows, nCols = int(shape[0]), int(shape[1])
    chunks = (min(max(int(chunkRows), 1), max(nRows, 1)), max(nCols, 1))

    kwargs = {
        "shape": (nRows, nCols),
        "dtype": dtype,
        "chunks": chunks,
    }

    if compression is not None and str(compression).lower() not in ("", "none", "false"):
        kwargs["compression"] = str(compression)
        if str(compression).lower() == "gzip":
            kwargs["compression_opts"] = int(compressionLevel)

    return h5.create_dataset(path, **kwargs)


def createShortDcHdf5File(
    h5Path,
    fiberSpecs,
    times,
    storageDtype="float32",
    compression="gzip",
    compressionLevel=4,
    chunkRows=256,
):
    h5py = requireH5py()

    h5Path = Path(h5Path)
    h5Path.parent.mkdir(parents=True, exist_ok=True)

    dtype = np.dtype(storageDtype)
    nTimes = int(len(times))

    datasetHandles = {}

    h5 = h5py.File(h5Path, "w")

    try:
        h5.attrs["format"] = "FiberModeling shortDc dense HDF5"
        h5.attrs["schema_version"] = "1.0"
        h5.attrs["uses_wide_csv"] = False
        h5.attrs["uses_nan_padding_across_fibers"] = False

        timeDs = h5.create_dataset(
            "/time/t_ms",
            data=np.asarray(times, dtype=np.float64),
            dtype=np.float64,
        )
        timeDs.attrs["unit"] = "ms"
        timeDs.attrs["description"] = "scheduled sample times"

        for fiberSpec in fiberSpecs:
            fiberLabel = fiberSpec["fiber_label"]
            fiberGroup = h5.require_group(f"/fibers/{fiberLabel}")
            record = fiberSpec["record"]

            fiberGroup.attrs["instance_label"] = str(record.instanceLabel)
            fiberGroup.attrs["author"] = str(record.authorName)
            fiberGroup.attrs["fiber_type"] = str(record.fiberTypeLabel)
            fiberGroup.attrs["n_compartments"] = int(utils.getFiberNComps(record.fiber))

            compRows = fiberSpec["compartment_rows"]
            allCompIdx = np.array([int(row["comp_idx"]) for row in compRows], dtype=np.int32)
            h5.require_group(f"/fibers/{fiberLabel}/compartments")
            h5.create_dataset(f"/fibers/{fiberLabel}/compartments/comp_idx", data=allCompIdx)
            h5.create_dataset(
                f"/fibers/{fiberLabel}/compartments/x0_um",
                data=np.array([float(row["x0_um"]) for row in compRows], dtype=np.float64),
            )
            h5.create_dataset(
                f"/fibers/{fiberLabel}/compartments/x1_um",
                data=np.array([float(row["x1_um"]) for row in compRows], dtype=np.float64),
            )
            h5.create_dataset(
                f"/fibers/{fiberLabel}/compartments/xc_um",
                data=np.array([float(row["xc_um"]) for row in compRows], dtype=np.float64),
            )

            for datasetPath in sorted(fiberSpec["dataset_specs_by_path"].keys()):
                dsSpec = fiberSpec["dataset_specs_by_path"][datasetPath]
                compIdxs = np.array(dsSpec["comp_idxs"], dtype=np.int32)
                nCols = int(len(compIdxs))

                compIdxPath = dsSpec["comp_idx_path"]
                h5.require_group(compIdxPath.rsplit("/", 1)[0])
                h5.create_dataset(compIdxPath, data=compIdxs, dtype=np.int32)

                ds = createHdf5Dataset(
                    h5=h5,
                    path=datasetPath,
                    shape=(nTimes, nCols),
                    dtype=dtype,
                    chunkRows=chunkRows,
                    compression=compression,
                    compressionLevel=compressionLevel,
                )

                ds.attrs["unit"] = str(dsSpec["unit"])
                ds.attrs["category"] = str(dsSpec["category"])
                ds.attrs["kind"] = str(dsSpec["kind"])
                ds.attrs["mechanism"] = str(dsSpec["mechanism"])
                ds.attrs["variable"] = str(dsSpec["variable"])
                ds.attrs["state_label"] = str(dsSpec["state_label"])
                ds.attrs["array_index"] = str(dsSpec["array_index"])
                ds.attrs["comp_idx_dataset"] = str(compIdxPath)
                ds.attrs["axis_0"] = "time"
                ds.attrs["axis_1"] = "comp_idx"

                datasetHandles[datasetPath] = ds

        return h5, datasetHandles

    except Exception:
        h5.close()
        raise


def advanceNeuronToSampleTime(targetT, timeToleranceMs):
    targetT = float(targetT)
    currentT = float(h.t)

    if targetT > currentT + timeToleranceMs:
        h.continuerun(targetT)
        return

    if targetT < currentT - timeToleranceMs:
        raise RuntimeError(
            f"shortDc sample target time {targetT:.12f} ms is behind "
            f"current h.t {currentT:.12f} ms by {currentT - targetT:.12g} ms. "
            f"Tolerance is {timeToleranceMs:.12g} ms."
        )


def streamShortDcSamplesToHdf5(
    fiberSpecs,
    datasetHandles,
    times,
    storageDtype="float32",
    chunkRows=256,
    progressEveryRows=1000,
):
    times = np.asarray(times, dtype=float)
    dtype = np.dtype(storageDtype)
    nTimes = int(len(times))
    chunkRows = max(int(chunkRows), 1)

    timeToleranceMs = max(
        1e-4,
        0.1 * float(h.dt),
    )

    allDatasetSpecs = []
    for fiberSpec in fiberSpecs:
        for datasetPath in sorted(fiberSpec["dataset_specs_by_path"].keys()):
            dsSpec = fiberSpec["dataset_specs_by_path"][datasetPath]
            allDatasetSpecs.append(dsSpec)

    for chunkStart in range(0, nTimes, chunkRows):
        chunkEnd = min(chunkStart + chunkRows, nTimes)
        nChunk = chunkEnd - chunkStart

        buffers = {}
        for dsSpec in allDatasetSpecs:
            nCols = int(len(dsSpec["refs"]))
            buffers[dsSpec["dataset_path"]] = np.empty((nChunk, nCols), dtype=dtype)

        for localRow, globalRow in enumerate(range(chunkStart, chunkEnd)):
            targetT = float(times[globalRow])
            advanceNeuronToSampleTime(targetT, timeToleranceMs=timeToleranceMs)

            for dsSpec in allDatasetSpecs:
                refs = dsSpec["refs"]
                row = buffers[dsSpec["dataset_path"]][localRow, :]

                for colIndex, ref in enumerate(refs):
                    row[colIndex] = readPointerValue(ref)

        for dsSpec in allDatasetSpecs:
            path = dsSpec["dataset_path"]
            datasetHandles[path][chunkStart:chunkEnd, :] = buffers[path]

        if progressEveryRows is not None and progressEveryRows > 0:
            if chunkEnd == nTimes or chunkEnd % int(progressEveryRows) == 0:
                print(
                    f"  shortDc HDF5 rows written: {chunkEnd}/{nTimes}; "
                    f"h.t = {float(h.t):.6f} ms",
                    flush=True,
                )


def writeShortDcFullHdf5Output(
    outDir,
    fiberRecords,
    runStartMs,
    runEndMs,
    sampleDt,
    amp,
    zHeight,
    storageDtype="float32",
    compression="gzip",
    compressionLevel=4,
    chunkRows=256,
    maxVextLayers=4,
):
    """
    Stream shortDc dense full-compartment traces to HDF5.

    Output files:
        short_dc_full_state.h5
        short_dc_signal_catalog.csv
        short_dc_compartment_metadata.csv
        short_dc_manifest.json

    HDF5 datasets use shape:
        n_time x n_recorded_compartments_for_that_variable

    Recorded data are potentials, Nernst/reversal potentials, ion
    concentrations, and explicitly listed NEURON-computed current densities.
    Gating/STATE variables are intentionally not exported by shortDc.

    Every dataset has a matching comp_idx dataset. This avoids NaN-padded
    columns for variables that do not exist in all compartments or all fibers.
    """

    outDir = Path(outDir)
    outDir.mkdir(parents=True, exist_ok=True)

    times = makeShortDcTimeVector(
        runStartMs=runStartMs,
        runEndMs=runEndMs,
        sampleDt=sampleDt,
    )

    fiberSpecs = discoverShortDcHdf5Specs(
        fiberRecords=fiberRecords,
        maxVextLayers=maxVextLayers,
    )

    h5Path = outDir / "short_dc_full_state.h5"

    h5, datasetHandles = createShortDcHdf5File(
        h5Path=h5Path,
        fiberSpecs=fiberSpecs,
        times=times,
        storageDtype=storageDtype,
        compression=compression,
        compressionLevel=compressionLevel,
        chunkRows=chunkRows,
    )

    try:
        streamShortDcSamplesToHdf5(
            fiberSpecs=fiberSpecs,
            datasetHandles=datasetHandles,
            times=times,
            storageDtype=storageDtype,
            chunkRows=chunkRows,
            progressEveryRows=max(1000, int(chunkRows)),
        )

        h5.flush()
    finally:
        h5.close()

    catalogRows = []
    compartmentRows = []

    for fiberSpec in fiberSpecs:
        catalogRows.extend(fiberSpec["catalog_rows"])
        compartmentRows.extend(fiberSpec["compartment_rows"])

    catalogPath = outDir / "short_dc_signal_catalog.csv"
    writeRowsCsv(catalogPath, catalogRows)

    compPath = outDir / "short_dc_compartment_metadata.csv"
    writeRowsCsv(compPath, compartmentRows)

    nDatasets = int(sum(len(fiberSpec["dataset_specs_by_path"]) for fiberSpec in fiberSpecs))
    nRecordedCompColumns = int(
        sum(
            len(dsSpec["comp_idxs"])
            for fiberSpec in fiberSpecs
            for dsSpec in fiberSpec["dataset_specs_by_path"].values()
        )
    )

    manifest = {
        "simulation_type": "shortDc",
        "storage_format": "hdf5",
        "schema_version": "1.0",
        "run_start_ms": float(runStartMs),
        "run_end_ms": float(runEndMs),
        "sample_dt_ms": float(sampleDt),
        "model_dt_ms": float(h.dt),
        "dc_amp_nA": float(amp),
        "electrode_z_um": float(zHeight),
        "n_time_rows": int(len(times)),
        "storage_dtype": str(np.dtype(storageDtype)),
        "compression": None if compression is None else str(compression),
        "compression_level": int(compressionLevel),
        "hdf5_chunk_rows": int(chunkRows),
        "n_hdf5_signal_datasets": nDatasets,
        "n_recorded_compartment_columns_across_datasets": nRecordedCompColumns,
        "n_compartments_total": int(sum(utils.getFiberNComps(record.fiber) for record in fiberRecords)),
        "recorded_categories": sorted(set(str(row.get("category", "")) for row in catalogRows)),
        "notes": [
            "Datasets are grouped by fiber and variable.",
            "Each dataset has shape n_time x n_recorded_compartments_for_that_variable.",
            "Use the matching comp_idx dataset to map data columns back to compartments.",
            "No NaN padding is used across fibers or across mechanism-specific compartment subsets.",
            "Gating/STATE variables are not exported in shortDc; current densities are exported directly from NEURON variables.",
            "Kdyn/Nadyn kinetic flux terms are not exposed as recordable RANGE variables in the current .mod files.",
        ],
        "files": {
            "hdf5": h5Path.name,
            "signal_catalog": catalogPath.name,
            "compartment_metadata": compPath.name,
            "manifest": "short_dc_manifest.json",
        },
    }

    manifestPath = outDir / "short_dc_manifest.json"

    with open(manifestPath, "w", encoding="utf-8") as fp:
        json.dump(manifest, fp, indent=2)

    print(f"Short DC HDF5 output saved: {h5Path}")
    print(f"Short DC signal catalog saved: {catalogPath}")
    print(f"Short DC compartment metadata saved: {compPath}")
    print(f"Short DC manifest saved: {manifestPath}")

    return {
        "hdf5": h5Path,
        "catalog": catalogPath,
        "compartment_metadata": compPath,
        "manifest": manifestPath,
    }


# Backward-compatible wrapper. It is intentionally no longer used by main.py.
def writeShortDcFullOutput(*args, **kwargs):
    raise RuntimeError(
        "writeShortDcFullOutput() was the old wide-CSV shortDc writer. "
        "Use writeShortDcFullHdf5Output() instead."
    )


# =============================================================================
# RECORDER CLEANUP
# =============================================================================

def clearRecordedVectorData(tVec, recs):
    """
    Clear recorded samples but keep Vector.record connections active.

    Use this between checkpoint chunks.

    Do NOT use stimulation.removeVectorRecorder() between chunks, because that
    detaches the recorders. The checkpointed simulations create recorders once,
    call h.frecord_init() once, then clear vector contents after each chunk.
    """

    tVec.resize(0)

    for _, vec in recs:
        vec.resize(0)

def removeVectorRecorder(vec):
    """
    Detach a NEURON Vector from record/play lists and clear its data.

    This must be aggressive because stale Vector.record registrations can
    crash NEURON on the next h.frecord_init().
    """

    if vec is None:
        return

    # Newer NEURON versions expose record_remove().
    try:
        vec.record_remove()
    except Exception:
        pass

    # In many NEURON builds, play_remove() also removes record/play linkage.
    # This is useful as a fallback when record_remove() is unavailable or
    # incomplete.
    try:
        vec.play_remove()
    except Exception:
        pass

    try:
        vec.resize(0)
    except Exception:
        pass


def clearRecorders(tVec, recs):
    """
    Detach and clear temporary Vector.record vectors.
    """

    removeVectorRecorder(tVec)

    for _, vec in recs:
        removeVectorRecorder(vec)


# =============================================================================
# RESET
# =============================================================================

def resetFibersToRest(fiberRecords):
    for record in fiberRecords:
        fiber = record.fiber

        if hasattr(fiber, "resetToRest"):
            fiber.resetToRest()
            continue
        
        if hasattr(fiber, "resetToVr"):
            fiber.resetToVr()
        
        if hasattr(fiber, "resetIonConcentrations"):
            fiber.resetIonConcentrations()



# =============================================================================
# DC FIELD
# =============================================================================

def setFiberDcField(fiber, compIndex, zHeight, amp):
    """
    Set the extracellular DC field for one fiber using a selected compartment
    as the electrode x-location.
    """

    xElec = utils.getFiberCompartmentCenter(fiber, compIndex)

    fiber.xElec = xElec
    fiber.zElec = zHeight
    fiber.Ielec = amp

    if not hasattr(fiber, "setExtracellularField"):
        raise AttributeError(
            "Fiber does not expose setExtracellularField(). "
            "DC field setup requires this HOC method."
        )

    fiber.setExtracellularField()


def setupDcFields(fiberRecords, zHeight, amp):
    """
    Place the DC electrode over each fiber's middle compartment/node.
    """

    for record in fiberRecords:
        fiber = record.fiber

        if utils.hasNodeIndexing(fiber):
            compIdx = utils.getMiddleNodeCompIndex(fiber)
        else:
            compIdx = utils.getMiddleCompIndex(fiber)

        setFiberDcField(
            fiber=fiber,
            compIndex=compIdx,
            zHeight=zHeight,
            amp=amp,
        )


def saveFiberExtracellularGeometry(record, outDir):
    """
    Save x0, x1, and endpoint extracellular potentials for one fiber.
    """

    fiber = record.fiber
    outDir = Path(outDir)
    outDir.mkdir(parents=True, exist_ok=True)

    nComps = utils.getFiberNComps(fiber)

    x0 = np.empty(nComps)
    x1 = np.empty(nComps)
    ve0 = np.empty(nComps)
    ve1 = np.empty(nComps)

    for k in range(nComps):
        sec = utils.getCompSection(fiber, k)

        x0[k] = float(fiber.x0_comp.x[k])
        x1[k] = float(fiber.x1_comp.x[k])
        ve0[k] = float(sec(0.0).e_extracellular)
        ve1[k] = float(sec(1.0).e_extracellular)

    label = utils.sanitizeLabel(record.instanceLabel)
    outPath = outDir / f"{label}_x_and_Ve.csv"

    np.savetxt(
        outPath,
        np.c_[x0, x1, ve0, ve1],
        delimiter=",",
        header="x0_um,x1_um,Ve0_mV,Ve1_mV",
        comments="",
    )


def saveExtracellularGeometry(fiberRecords, outDir):
    for record in fiberRecords:
        saveFiberExtracellularGeometry(record, outDir)
        
def makeDcCheckpointEndTimes(runT, checkpointT):
    """
    Make strictly increasing checkpoint end times for DC simulations.

    Example:
        runT = 20, checkpointT = 20
            -> [20]

        runT = 2000, checkpointT = 100
            -> [100, 200, ..., 2000]
    """

    runT = float(runT)
    checkpointT = float(checkpointT)

    if runT <= 0:
        raise ValueError("runT must be > 0")

    if checkpointT <= 0:
        raise ValueError("checkpointT must be > 0")

    endTimes = []
    t = checkpointT

    while t < runT - 1e-12:
        endTimes.append(float(t))
        t += checkpointT

    endTimes.append(float(runT))

    return endTimes