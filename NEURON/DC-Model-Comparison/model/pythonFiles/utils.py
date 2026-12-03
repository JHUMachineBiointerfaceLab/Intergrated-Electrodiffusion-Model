# -*- coding: utf-8 -*-

from pathlib import Path
import datetime
import bisect
import re
import sys


# =============================================================================
# BASIC SCRIPT/PATH SETUP
# =============================================================================

def printDateTime(label):
    d = datetime.datetime.now()
    print(f"\n{label} at {d}.\n")

def makeExperimentString(programStartTime, modelNames):
    """
    Example:
        2026-06-30-18-04 bellinger tigerholm
    """

    timeString = programStartTime.strftime("%Y-%m-%d-%H-%M-%S")

    cleanModelNames = []
    for modelName in modelNames:
        cleanModelNames.append(sanitizeLabel(modelName))

    modelString = " ".join(cleanModelNames)

    return f"{timeString} {modelString}"


def makeExperimentPath(projectRoot: Path, programStartTime, modelNames):
    dataPath = Path(projectRoot) / "data"
    expString = makeExperimentString(programStartTime, modelNames)
    expDataPath = dataPath / expString

    expDataPath.mkdir(parents=True, exist_ok=False)

    return expDataPath


# =============================================================================
# FIBER ACCESS HELPERS
# =============================================================================

def getFiberNComps(fiber):
    return int(fiber.N_comps)


def getFiberLength(fiber):
    if hasattr(fiber, "fiberLength"):
        return float(fiber.fiberLength)

    nComps = getFiberNComps(fiber)
    return float(fiber.x1_comp.x[nComps - 1])


_compListCache = {}


def getCompList(fiber):
    """
    Return an indexable Python list of ordered compartment sections.

    Handles:
        - HOC SectionList, e.g. fiber.comp = fiber.sl
        - HOC List of SectionRefs
        - Python list / array of Sections
    """

    cacheKey = int(fiber.__hash__()) if hasattr(fiber, "__hash__") else id(fiber)

    if cacheKey in _compListCache:
        return _compListCache[cacheKey]

    compContainer = fiber.comp

    if hasattr(compContainer, "o"):
        compList = []

        for i in range(int(fiber.N_comps)):
            compObj = compContainer.o(i)

            if hasattr(compObj, "sec"):
                compList.append(compObj.sec)
            else:
                compList.append(compObj)

    else:
        try:
            compList = [sec for sec in compContainer]
        except TypeError:
            compList = [
                compContainer[i]
                for i in range(int(fiber.N_comps))
            ]

    if len(compList) != int(fiber.N_comps):
        raise RuntimeError(
            f"comp list has {len(compList)} sections, expected {int(fiber.N_comps)}"
        )

    _compListCache[cacheKey] = compList

    return compList


def getCompSection(fiber, compIndex):
    compList = getCompList(fiber)
    return compList[int(compIndex)]


def getCompSegment(fiber, compIndex, x=0.5):
    return getCompSection(fiber, compIndex)(x)


def getFiberCompartmentCenter(fiber, compIndex):
    compIndex = int(compIndex)
    return 0.5 * (
        float(fiber.x0_comp.x[compIndex]) +
        float(fiber.x1_comp.x[compIndex])
    )


def getFiberCompartmentBounds(fiber, compIndex):
    compIndex = int(compIndex)

    return (
        float(fiber.x0_comp.x[compIndex]),
        float(fiber.x1_comp.x[compIndex]),
    )


def findCompartmentIdxNearX(fiber, x):
    """
    Return the compartment whose interval contains x, using x1_comp as the
    right-side edge array.

    Clamp at the fiber ends.
    """

    nComps = getFiberNComps(fiber)

    x1 = [float(fiber.x1_comp.x[i]) for i in range(nComps)]

    idx = bisect.bisect_right(x1, float(x))

    if idx < 0:
        return 0

    if idx >= nComps:
        return nComps - 1

    return int(idx)


def getMiddleCompIndex(fiber):
    nComps = getFiberNComps(fiber)
    return int((nComps - 1) / 2)


def hasNodeIndexing(fiber):
    return (
        hasattr(fiber, "N_nodes")
        and hasattr(fiber, "comp_idx_node")
        and int(fiber.N_nodes) > 0
    )


def getNodeCompIndex(fiber, nodeIndex):
    if not hasNodeIndexing(fiber):
        raise AttributeError("Fiber does not expose N_nodes and comp_idx_node.")

    nodeIndex = int(nodeIndex)
    nNodes = int(fiber.N_nodes)

    if nodeIndex < 0 or nodeIndex >= nNodes:
        raise IndexError(f"nodeIndex {nodeIndex} is outside 0..{nNodes - 1}")

    return int(fiber.comp_idx_node.x[nodeIndex])


def getMiddleNodeIndex(fiber):
    if not hasNodeIndexing(fiber):
        raise AttributeError("Fiber does not expose node indexing.")

    return int((int(fiber.N_nodes) - 1) / 2)


def getMiddleNodeCompIndex(fiber):
    return getNodeCompIndex(fiber, getMiddleNodeIndex(fiber))


def getMirroredNodeIndex(fiber, nodeIndex):
    if not hasNodeIndexing(fiber):
        raise AttributeError("Fiber does not expose node indexing.")

    return int(fiber.N_nodes) - 1 - int(nodeIndex)


def getSectionTypeAndIndex(sec):
    """
    Parse section type and section-type-specific index from a NEURON section.

    Example:
        BellingerFiberBuilder[0].node[3]

    returns:
        ("node", 3)
    """

    secName = sec.name()
    lastPart = secName.split(".")[-1]

    match = re.match(r"^([A-Za-z_]\w*)\[(\d+)\]$", lastPart)

    if match is None:
        raise ValueError(f"Could not parse section name: {secName}")

    sectionType = match.group(1)
    sectionTypeIndex = int(match.group(2))

    return sectionType, sectionTypeIndex


def sanitizeLabel(label):
    clean = re.sub(r"[^A-Za-z0-9_]+", "_", str(label))
    clean = clean.strip("_")

    if clean == "":
        clean = "fiber"

    return clean

# =============================================================================
# TERMINAL LOGGING
# =============================================================================

class TeeStream:
    """
    Write terminal output to multiple streams.

    Used by TeeOutput so print() output still appears in the terminal while it
    is also copied to a run-local text log.
    """

    def __init__(self, *streams):
        self.streams = streams

    def write(self, data):
        for stream in self.streams:
            stream.write(data)
        return len(data)

    def flush(self):
        for stream in self.streams:
            stream.flush()

    def isatty(self):
        return any(getattr(stream, "isatty", lambda: False)() for stream in self.streams)


class TeeOutput:
    """
    Context manager that duplicates stdout and stderr to a log file.
    """

    def __init__(self, logPath):
        self.logPath = Path(logPath)
        self.logFile = None
        self.oldStdout = None
        self.oldStderr = None

    def __enter__(self):
        self.logPath.parent.mkdir(parents=True, exist_ok=True)
        self.logFile = open(self.logPath, "w", encoding="utf-8")
        self.oldStdout = sys.stdout
        self.oldStderr = sys.stderr
        sys.stdout = TeeStream(self.oldStdout, self.logFile)
        sys.stderr = TeeStream(self.oldStderr, self.logFile)
        return self

    def __exit__(self, excType, excValue, tracebackObj):
        sys.stdout = self.oldStdout
        sys.stderr = self.oldStderr

        if self.logFile is not None:
            self.logFile.flush()
            self.logFile.close()

        return False
