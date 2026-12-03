# -*- coding: utf-8 -*-

from pathlib import Path
from dataclasses import dataclass, field, replace
import datetime
import sys
import traceback

# -------------------------------------------------------------------------
# Make model/python importable without changing the working directory.
# -------------------------------------------------------------------------

MODEL_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = MODEL_ROOT.parent
PYTHON_ROOT = MODEL_ROOT / "pythonFiles"
NEURON_ROOT = MODEL_ROOT / "neuronFiles"

if str(PYTHON_ROOT) not in sys.path:
    sys.path.insert(0, str(PYTHON_ROOT))

# -------------------------------------------------------------------------
# Custom imports
# -------------------------------------------------------------------------

import utils
import fiberloader
import stimulation
import checkpoint

from neuron import h


# =============================================================================
# OPTIONS
# =============================================================================

@dataclass
class FiberRequest:
    authorName: str
    fiberTypeLabel: str
    instanceLabel: str


# SET SIMULATION SELECTIONS HERE - default runs below.
@dataclass
class SimulationSelection:
    runShortPulse: bool = False
    runShortDc: bool = True
    runRepetitivePulse: bool = False
    runDc: bool = False


# SET SIMULATION OPTIONS HERE - default runs below.
@dataclass
class SimOptions:
    dt: float = 0.001
    denseDtScaler: int = 10     # dense logger dt = dt * denseDtScaler

    # DC field options.
    amp: float = 500 * 1e3
    zHeight: float = 500.0

    # Run durations when restartFromSavPath is None.
    # If restartFromSavPath is set and restartRunTimeMode == "relative",
    # these are interpreted as durations after the restored state time.
    shortPulseRunT: float = 50.0

    # Short dense DC diagnostic run. This is always interpreted as a duration
    # after the initialized/restored start time. It logs every dt.
    shortDcRunT: float = 50.0

    # Short-DC dense full-state storage. HDF5 avoids the very large wide-CSV
    # output and avoids NaN padding across fibers/mechanisms.
    shortDcStorageFormat: str = "hdf5"     # currently "hdf5"
    shortDcStorageDtype: str = "float32"   # "float32" or "float64"
    shortDcCompression: str | None = "gzip"
    shortDcCompressionLevel: int = 4
    shortDcHdf5ChunkRows: int = 256
    shortDcMaxVextLayers: int = 4

    repetitivePulseRunT: float = 10e3
    dcRunT: float = 45e3

    shortPulsePer: float = 1e9
    repetitivePulsePer: float = 500.0

    # Shared base pulse options. The period is set per experiment.
    pulseOptions: object = None

    # Optional per-fiber pulse amplitudes. Instance-label entries override
    # model-key entries. Leave both empty to use pulseOptions.amp for all fibers.
    pulseAmpByInstanceLabel: dict[str, float] = field(
        default_factory=lambda: {
            "bellinger2_aFiber": 1.0,
            "tigerholm2_cFiber": 5.0,
        }
    )
    pulseAmpByModelKey: dict[tuple[str, str], float] = field(default_factory=dict)

    # Checkpoint schedules.
    dcCheckpointT: float = 1e3
    saveInitialCheckpoint: bool = True

    # Chunk logger options.
    sparseSampleDt: float = 1.0
    repetitiveDenseDurationMs: float = 100.0
    denseBeforeMs: float = 0.05       # retained for DC threshold-trigger dense windows
    denseAfterMs: float = 100.0         # retained for DC threshold-trigger dense windows

    injectedNodeIdx: int = 1

    # Restart options. restartFromSavPath may point directly to state_t*.sav or
    # to a checkpoint_XXXXXX directory containing one state_t*.sav.
    restartFromSavPath: str | None = None
    restartRunTimeMode: str = "relative"   # "relative" or "absolute"

    # For pulse runs from a restored state, delay is normally interpreted as
    # restored h.t + pulseOptions.delay.
    restartPulseDelayMode: str = "relative_to_restore"  # or "absolute"

    # Restore order for pulse experiments:
    #   "after_stimulation_setup" is the safer mode when restoring a state saved
    #       from the same pulse experiment because the point processes already
    #       exist before restore.
    #   "before_stimulation_setup" can be tried when restoring from one
    #       experiment and applying a different pulse test from that state.
    restartRestoreOrder: str = "after_stimulation_setup"

    fiberRequests: list[FiberRequest] = field(
        default_factory=lambda: [
            FiberRequest(
                authorName="bellinger",
                fiberTypeLabel="aFiber",
                instanceLabel="bellinger_aFiber",
            ),
            FiberRequest(
                authorName="tigerholm",
                fiberTypeLabel="cFiber",
                instanceLabel="tigerholm_cFiber",
            ),
            FiberRequest(
                authorName="tigerholm2",
                fiberTypeLabel="cFiber",
                instanceLabel="tigerholm2_cFiber",
            ),
        ]
    )
    

             


# =============================================================================
# MODEL REGISTRY
# =============================================================================

def makeModelRegistry():
    """
    This is the only place that should know folder names, HOC filenames, and
    HOC template names.
    """

    return {
        ("bellinger", "aFiber"): fiberloader.FiberModelSpec(
            authorName="bellinger",
            fiberTypeLabel="aFiber",
            modelFolder="bellinger",
            hocFile="bellingerFiberbuilder.hoc",
            templateName="BellingerFiberBuilder",
            mechanismFolders=("bellinger","sharedDyn",),
            acceptsFiberLength=False,
            matchFirstFiberLength=False,
        ),
        ("tigerholm", "cFiber"): fiberloader.FiberModelSpec(
            authorName="tigerholm",
            fiberTypeLabel="cFiber",
            modelFolder="tigerholm",
            hocFile="tigerholmFiberbuilder.hoc",
            templateName="TigerholmFiberBuilder",
            mechanismFolders=("tigerholm","sharedDyn",),
            acceptsFiberLength=True,
            matchFirstFiberLength=True,
        ),
        ("bellinger2", "aFiber"): fiberloader.FiberModelSpec(
            authorName="bellinger2",
            fiberTypeLabel="aFiber",
            modelFolder="sharedDyn",
            hocFile="Bellinger2FiberBuilder.hoc",
            templateName="Bellinger2FiberBuilder",
            mechanismFolders=("sharedDyn",),
            acceptsFiberLength=False,
            matchFirstFiberLength=False,
        ),
        ("tigerholm2", "cFiber"): fiberloader.FiberModelSpec(
            authorName="tigerholm2",
            fiberTypeLabel="cFiber",
            modelFolder="sharedDyn",
            hocFile="Tigerholm2FiberBuilder.hoc",
            templateName="Tigerholm2FiberBuilder",
            mechanismFolders=("tigerholm", "sharedDyn"),
            acceptsFiberLength=True,
            matchFirstFiberLength=True, 
        ),
    }


# =============================================================================
# SETUP
# =============================================================================

def buildFiberInputs(options):
    modelRegistry = makeModelRegistry()
    fiberInputs = []

    for request in options.fiberRequests:
        key = (request.authorName, request.fiberTypeLabel)

        if key not in modelRegistry:
            raise KeyError(
                f"No model registered for authorName={request.authorName!r}, "
                f"fiberTypeLabel={request.fiberTypeLabel!r}"
            )

        fiberInputs.append(
            fiberloader.FiberBuildInput(
                spec=modelRegistry[key],
                instanceLabel=request.instanceLabel,
            )
        )

    return fiberInputs


def getIncludedModelNames(options):
    modelNames = []

    for request in options.fiberRequests:
        if request.authorName not in modelNames:
            modelNames.append(request.authorName)

    return modelNames


def printFiberSummary(fiberRecords):
    print("\nBuilt fibers:")

    for record in fiberRecords:
        fiber = record.fiber
        nComps = utils.getFiberNComps(fiber)
        fiberLength = utils.getFiberLength(fiber)

        print(f"  {record.instanceLabel}")
        print(f"    author:       {record.authorName}")
        print(f"    type label:   {record.fiberTypeLabel}")
        print(f"    N_comps:      {nComps}")
        print(f"    fiber length: {fiberLength:g} um")


def prepareRun(options, programStartTime=None, expDataPath=None):
    if expDataPath is None:
        if programStartTime is None:
            programStartTime = datetime.datetime.now()

        modelNames = getIncludedModelNames(options)
        expDataPath = utils.makeExperimentPath(
            projectRoot=PROJECT_ROOT,
            programStartTime=programStartTime,
            modelNames=modelNames,
        )

    fiberInputs = buildFiberInputs(options)

    loader = fiberloader.NEURONFiberLoader(
        modelRoot=NEURON_ROOT,
        dt=options.dt,
    )

    loader.setupNeuron()
    loader.loadSharedMechanisms("stimulation")
    fiberRecords = loader.buildFibers(fiberInputs)

    printFiberSummary(fiberRecords)

    return expDataPath, loader, fiberRecords


def getDenseSampleDt(options):
    denseDtScaler = int(options.denseDtScaler)

    if denseDtScaler < 1:
        raise ValueError("options.denseDtScaler must be >= 1")

    return float(options.dt) * denseDtScaler


def getOrCreatePulseOptions(options, pulsePer):
    """
    Use one shared base PulseOptions object.
    """

    pulsePer = float(pulsePer)

    if options.pulseOptions is None:
        options.pulseOptions = stimulation.PulseOptions(
            delay=2.0,
            dur=0.5,
            per=pulsePer,
            ipi=0.1,
            amp=5.0,
            pulseType="monophasic",
            firstPhaseSign=1.0,
        )
    else:
        options.pulseOptions.per = pulsePer

    print(f"  pulse period set to: {options.pulseOptions.per} ms")

    return options.pulseOptions


def resolveRestartStatePath(options):
    if options.restartFromSavPath is None:
        return None

    path = Path(options.restartFromSavPath)

    if path.is_dir():
        return checkpoint.findStateFileInCheckpoint(path)

    return path


def getRestartTimeEstimate(options):
    statePath = resolveRestartStatePath(options)

    if statePath is None:
        return 0.0

    parsed = checkpoint.parseCheckpointTimeFromStatePath(statePath)

    if parsed is None:
        print(
            "Warning: could not parse restart time from state filename. "
            "Using current h.t estimate for pulse scheduling."
        )
        return float(h.t)

    return float(parsed)


def getRunEndTime(options, requestedRunT, runStartMs):
    mode = str(options.restartRunTimeMode).lower()

    if options.restartFromSavPath is not None and mode == "relative":
        return float(runStartMs) + float(requestedRunT)

    if mode not in ("relative", "absolute"):
        raise ValueError("options.restartRunTimeMode must be 'relative' or 'absolute'.")

    return float(requestedRunT)


def makeRuntimePulseOptions(options, pulsePer, runStartMs):
    basePulseOptions = getOrCreatePulseOptions(
        options=options,
        pulsePer=pulsePer,
    )

    runtimePulseOptions = replace(basePulseOptions)

    if options.restartFromSavPath is not None:
        if str(options.restartPulseDelayMode).lower() == "relative_to_restore":
            runtimePulseOptions.delay = float(runStartMs) + float(basePulseOptions.delay)
        elif str(options.restartPulseDelayMode).lower() == "absolute":
            runtimePulseOptions.delay = float(basePulseOptions.delay)
        else:
            raise ValueError(
                "options.restartPulseDelayMode must be 'relative_to_restore' or 'absolute'."
            )

    return runtimePulseOptions


def restoreStateIfRequested(options):
    statePath = resolveRestartStatePath(options)

    if statePath is None:
        return None

    saveState = checkpoint.restoreNeuronState(statePath)
    print(f"Restored NEURON state from: {statePath}")
    print(f"  restored h.t: {float(h.t):.6f} ms")

    return saveState


def initializeAndMaybeRestore(options, restoreAfterSetup=True):
    h.finitialize()

    if restoreAfterSetup:
        restoreStateIfRequested(options)

    h.frecord_init()


def printPulseAmplitudeSummary(fiberRecords, pulseOptions, options):
    print("  pulse amplitudes by fiber:")

    for record in fiberRecords:
        recordPulseOptions = stimulation.getPulseOptionsForFiberRecord(
            record=record,
            pulseOptions=pulseOptions,
            pulseAmpByInstanceLabel=options.pulseAmpByInstanceLabel,
            pulseAmpByModelKey=options.pulseAmpByModelKey,
        )
        print(f"    {record.instanceLabel}: {recordPulseOptions.amp:g} nA")


def finalizeRecorders(tVec, recs):
    if tVec is not None:
        stimulation.removeVectorRecorder(tVec)

    if recs is not None:
        for _, vec in recs:
            stimulation.removeVectorRecorder(vec)


# =============================================================================
# SIMULATION RUNNERS
# =============================================================================

def runShortPulseSimulation(fiberRecords, expDataPath, options):
    utils.printDateTime("Short pulse simulation started")
    print("\nSetting up short single-pulse simulation...\n")

    simDir = expDataPath / "shortPulse"
    simDir.mkdir(parents=True, exist_ok=True)

    restoreBeforeStimSetup = (
        options.restartFromSavPath is not None and
        str(options.restartRestoreOrder).lower() == "before_stimulation_setup"
    )

    if restoreBeforeStimSetup:
        h.finitialize()
        restoreStateIfRequested(options)
        runStartMs = float(h.t)
    else:
        if options.restartFromSavPath is None:
            stimulation.resetFibersToRest(fiberRecords)
        runStartMs = getRestartTimeEstimate(options)

    runEndMs = getRunEndTime(
        options=options,
        requestedRunT=options.shortPulseRunT,
        runStartMs=runStartMs,
    )

    pulseOptions = makeRuntimePulseOptions(
        options=options,
        pulsePer=options.shortPulsePer,
        runStartMs=runStartMs,
    )

    siteMap = stimulation.makeComparablePulseSiteMap(
        fiberRecords=fiberRecords,
        injectedNodeIdx=options.injectedNodeIdx,
    )

    stims = stimulation.setupPulseStimulationForFibers(
        fiberRecords=fiberRecords,
        siteMap=siteMap,
        pulseOptions=pulseOptions,
        pulseRunT=runEndMs,
        pulseAmpByInstanceLabel=options.pulseAmpByInstanceLabel,
        pulseAmpByModelKey=options.pulseAmpByModelKey,
    )

    denseSampleDt = getDenseSampleDt(options)

    tVec, recs = stimulation.setupShortPulseRecorders(
        fiberRecords=fiberRecords,
        siteMap=siteMap,
        sampleDt=denseSampleDt,
    )

    if restoreBeforeStimSetup:
        h.frecord_init()
    else:
        initializeAndMaybeRestore(
            options=options,
            restoreAfterSetup=(options.restartFromSavPath is not None),
        )
        runStartMs = float(h.t)
        runEndMs = getRunEndTime(
            options=options,
            requestedRunT=options.shortPulseRunT,
            runStartMs=runStartMs,
        )

    print("\nShort pulse settings:")
    print(f"  run start:    {runStartMs} ms")
    print(f"  run end:      {runEndMs} ms")
    print(f"  dt:           {options.dt} ms")
    print(f"  delay:        {pulseOptions.delay} ms")
    print(f"  pulse width:  {pulseOptions.dur} ms")
    print(f"  pulse type:   {pulseOptions.pulseType}")
    print(f"  first sign:   {pulseOptions.firstPhaseSign:g}")
    printPulseAmplitudeSummary(fiberRecords, pulseOptions, options)
    print(f"  output dir:   {simDir}")

    h.continuerun(runEndMs)

    stimulation.writeShortPulseOutput(
        outDir=simDir,
        tVec=tVec,
        recs=recs,
        siteMap=siteMap,
        fiberRecords=fiberRecords,
    )

    stimulation.disablePulseStims(stims)
    stimulation.clearRecorders(tVec, recs)

    print("\nShort pulse simulation complete.")



def runShortDcSimulation(fiberRecords, expDataPath, options):
    """
    Short, dense DC diagnostic simulation.

    This is intentionally not checkpointed. It samples every selected variable
    in every compartment at every model dt and streams the output to HDF5.

    HDF5 layout is grouped by fiber and by signal/mechanism state so variables
    that only exist in one fiber or in selected compartment types do not create
    NaN-padded columns elsewhere.
    """

    utils.printDateTime("Short DC simulation started")
    print("\nSetting up short dense DC simulation with HDF5 output...\n")

    simDir = expDataPath / "shortDc"
    simDir.mkdir(parents=True, exist_ok=True)

    # -------------------------------------------------------------------------
    # Initialize or restore model state, then apply the DC extracellular field.
    # shortDcRunT is treated as a duration after this start state.
    # -------------------------------------------------------------------------
    if options.restartFromSavPath is None:
        stimulation.resetFibersToRest(fiberRecords)

        stimulation.setupDcFields(
            fiberRecords=fiberRecords,
            zHeight=options.zHeight,
            amp=options.amp,
        )

        h.finitialize()

    else:
        h.finitialize()
        restoreStateIfRequested(options)

        stimulation.setupDcFields(
            fiberRecords=fiberRecords,
            zHeight=options.zHeight,
            amp=options.amp,
        )

    runStartMs = float(h.t)
    runEndMs = runStartMs + float(options.shortDcRunT)

    stimulation.saveExtracellularGeometry(
        fiberRecords=fiberRecords,
        outDir=simDir,
    )

    sampleDt = float(options.dt)

    storageFormat = str(getattr(options, "shortDcStorageFormat", "hdf5")).lower()

    if storageFormat not in ("hdf5", "h5"):
        raise ValueError(
            "shortDcStorageFormat currently supports only 'hdf5'. "
            "CSV is intentionally not used for full-compartment shortDc output."
        )

    print("\nShort DC settings:")
    print(f"  run start:          {runStartMs} ms")
    print(f"  run end:            {runEndMs} ms")
    print(f"  duration:           {options.shortDcRunT} ms")
    print(f"  dt / sample dt:     {sampleDt} ms")
    print(f"  DC amp:             {options.amp:g} nA")
    print(f"  electrode z:        {options.zHeight:g} um")
    print(f"  storage format:     HDF5")
    print(f"  storage dtype:      {options.shortDcStorageDtype}")
    print(f"  compression:        {options.shortDcCompression}")
    print(f"  HDF5 chunk rows:    {options.shortDcHdf5ChunkRows}")
    print(f"  output dir:         {simDir}")

    stimulation.writeShortDcFullHdf5Output(
        outDir=simDir,
        fiberRecords=fiberRecords,
        runStartMs=runStartMs,
        runEndMs=runEndMs,
        sampleDt=sampleDt,
        amp=options.amp,
        zHeight=options.zHeight,
        storageDtype=options.shortDcStorageDtype,
        compression=options.shortDcCompression,
        compressionLevel=options.shortDcCompressionLevel,
        chunkRows=options.shortDcHdf5ChunkRows,
        maxVextLayers=options.shortDcMaxVextLayers,
    )

    print("\nShort DC simulation complete.")
    utils.printDateTime("Short DC simulation complete")

def runRepetitivePulseSimulation(fiberRecords, expDataPath, options):
    utils.printDateTime("Repetitive pulse simulation started")
    print("\nSetting up repetitive pulse simulation...\n")

    simDir = expDataPath / "repetitivePulse"
    checkpointDir = simDir / "checkpoints"
    checkpointDir.mkdir(parents=True, exist_ok=True)

    restoreBeforeStimSetup = (
        options.restartFromSavPath is not None and
        str(options.restartRestoreOrder).lower() == "before_stimulation_setup"
    )

    # -------------------------------------------------------------------------
    # Establish run start before creating pulse timing.
    # -------------------------------------------------------------------------
    if restoreBeforeStimSetup:
        h.finitialize()
        restoreStateIfRequested(options)
        runStartMs = float(h.t)
    else:
        if options.restartFromSavPath is None:
            stimulation.resetFibersToRest(fiberRecords)

        runStartMs = getRestartTimeEstimate(options)

    runEndMs = getRunEndTime(
        options=options,
        requestedRunT=options.repetitivePulseRunT,
        runStartMs=runStartMs,
    )

    pulseOptions = makeRuntimePulseOptions(
        options=options,
        pulsePer=options.repetitivePulsePer,
        runStartMs=runStartMs,
    )

    # -------------------------------------------------------------------------
    # Pulse stimulation setup.
    #
    # Important:
    #   setupPulseStimulationForFibers() expects pulseRunT, not runT.
    # -------------------------------------------------------------------------
    siteMap = stimulation.makeComparablePulseSiteMap(
        fiberRecords=fiberRecords,
        injectedNodeIdx=options.injectedNodeIdx,
    )

    stims = stimulation.setupPulseStimulationForFibers(
        fiberRecords=fiberRecords,
        siteMap=siteMap,
        pulseOptions=pulseOptions,
        pulseRunT=runEndMs,
        pulseAmpByInstanceLabel=options.pulseAmpByInstanceLabel,
        pulseAmpByModelKey=options.pulseAmpByModelKey,
    )

    # -------------------------------------------------------------------------
    # Initialize / restore after point processes exist, if requested.
    #
    # Do not call initializeAndMaybeRestore() here because that helper calls
    # h.frecord_init(), which belongs to the old recorder path.
    # -------------------------------------------------------------------------
    if not restoreBeforeStimSetup:
        h.finitialize()

        if options.restartFromSavPath is not None:
            restoreStateIfRequested(options)

        runStartMs = float(h.t)

        runEndMs = getRunEndTime(
            options=options,
            requestedRunT=options.repetitivePulseRunT,
            runStartMs=runStartMs,
        )

    # -------------------------------------------------------------------------
    # Event times and checkpoint schedule.
    # -------------------------------------------------------------------------
    pulseOnsets = stimulation.makePulseOnsetTimes(
        pulseOptions=pulseOptions,
        runT=runEndMs,
    )

    chunkEndTimes = stimulation.makePeriodicCheckpointEndTimes(
        runStartT=runStartMs,
        runEndT=runEndMs,
        checkpointPeriod=options.repetitivePulsePer,
    )

    # -------------------------------------------------------------------------
    # Recorder site selection.
    # -------------------------------------------------------------------------
    monitorConfig = stimulation.makeRepetitivePulseMonitorConfig(
        fiberRecords=fiberRecords,
        injectedNodeIdx=options.injectedNodeIdx,
    )

    stimulation.printMonitorConfigSummary(
        fiberRecords=fiberRecords,
        monitorConfig=monitorConfig,
        title="Repetitive pulses checkpoint recorder selection:",
    )

    watchSpecs = checkpoint.makeWatchSpecs(
        fiberRecords=fiberRecords,
        monitorConfig=monitorConfig,
    )

    # -------------------------------------------------------------------------
    # Logger configuration.
    #
    # Explicit recorder bundles are created inside checkpoint.runOneCheckpoint().
    # Therefore:
    #   no checkpoint.makeChunkRecorder()
    #   no h.frecord_init()
    #   no finalizeRecorders()
    # -------------------------------------------------------------------------
    denseSampleDt = getDenseSampleDt(options)

    loggerConfig = checkpoint.VariableLoggerConfig(
        sparseSampleDt=options.sparseSampleDt,
        denseSampleDt=denseSampleDt,

        densePhaseDurationMs=options.repetitiveDenseDurationMs,
        splitDenseSparseChunks=True,
        includeDenseSparseBoundary=True,

        denseBeforeMs=options.denseBeforeMs,
        denseAfterMs=options.denseAfterMs,

        # Repetitive pulse dense logging is handled by fixed dense phase within
        # each checkpoint window, not threshold detection.
        denseEventTimes=[],
        thresholdEnabled=False,
        thresholdValue=-20.0,
        thresholdDirection="up",
        thresholdColumnSubstring="_Vm_mV",
    )

    print("\nRepetitive pulse settings:")
    print(f"  run start:             {runStartMs} ms")
    print(f"  run end:               {runEndMs} ms")
    print(f"  dt:                    {options.dt} ms")
    print(f"  pulse delay:           {pulseOptions.delay} ms")
    print(f"  pulse period:          {pulseOptions.per} ms")
    print(f"  pulse width:           {pulseOptions.dur} ms")
    print(f"  pulse type:            {pulseOptions.pulseType}")
    print(f"  first sign:            {pulseOptions.firstPhaseSign:g}")
    printPulseAmplitudeSummary(fiberRecords, pulseOptions, options)
    print(f"  dense chunk duration:  {loggerConfig.densePhaseDurationMs} ms")
    print(f"  dense sample dt:       {loggerConfig.denseSampleDt} ms")
    print(f"  sparse sample dt:      {loggerConfig.sparseSampleDt} ms")
    print(f"  checkpoint period:     {options.repetitivePulsePer} ms")
    print(f"  checkpoint count:      {len(chunkEndTimes)}")
    print(f"  first pulse onset:     {pulseOnsets[0] if pulseOnsets else 'none'} ms")
    print(f"  output dir:            {checkpointDir}")

    if len(chunkEndTimes) > 0:
        print(f"  first checkpoints:     {chunkEndTimes[:10]}")
        print(f"  last checkpoints:      {chunkEndTimes[-10:]}")

    try:
        if options.saveInitialCheckpoint:
            checkpoint.saveStateOnlyCheckpoint(
                checkpointIndex=0,
                checkpointTimeMs=float(h.t),
                baseOutdir=checkpointDir,
                loggerConfig=loggerConfig,
                reason="initial_repetitive_pulse_state",
            )

            print(
                f"Saved initial repetitive-pulse state checkpoint at "
                f"h.t = {float(h.t):.6f} ms",
                flush=True,
            )

        chunkStartMs = float(h.t)

        for checkpointIndex, chunkEndMs in enumerate(chunkEndTimes, start=1):
            chunkEndMs = float(chunkEndMs)
            currentT = float(h.t)

            if chunkEndMs <= currentT + 1e-12:
                raise RuntimeError(
                    f"Non-increasing repetitive-pulse checkpoint time at "
                    f"checkpoint_{checkpointIndex:06d}: "
                    f"chunkEndMs = {chunkEndMs:.6f} ms, h.t = {currentT:.6f} ms"
                )

            print(
                f"Running checkpoint_{checkpointIndex:06d}: "
                f"{chunkStartMs:.6f} -> {chunkEndMs:.6f} ms",
                flush=True,
            )

            checkpoint.runOneCheckpoint(
                fiberRecords=fiberRecords,
                watchSpecs=watchSpecs,
                checkpointIndex=checkpointIndex,
                chunkStartMs=chunkStartMs,
                chunkEndMs=chunkEndMs,
                baseOutdir=checkpointDir,
                monitorConfig=monitorConfig,
                loggerConfig=loggerConfig,
            )

            utils.printDateTime(
                f"Completed checkpoint_{checkpointIndex:06d} at "
                f"h.t = {float(h.t):.6f} ms",
            )

            chunkStartMs = float(chunkEndMs)

    finally:
        stimulation.disablePulseStims(stims)

    print("Repetitive pulse simulation complete.")
    utils.printDateTime("Repetitive pulse simulation complete")


def runDcSimulation(fiberRecords, expDataPath, options):
    utils.printDateTime("DC simulation started")
    print("Setting up DC simulation...")

    simDir = expDataPath / "dc"
    checkpointDir = simDir / "checkpoints"
    checkpointDir.mkdir(parents=True, exist_ok=True)

    # -------------------------------------------------------------------------
    # Initialize or restore model state
    # -------------------------------------------------------------------------
    if options.restartFromSavPath is None:
        stimulation.resetFibersToRest(fiberRecords)

        stimulation.setupDcFields(
            fiberRecords=fiberRecords,
            zHeight=options.zHeight,
            amp=options.amp,
        )

        h.finitialize()

    else:
        h.finitialize()
        restoreStateIfRequested(options)

        stimulation.setupDcFields(
            fiberRecords=fiberRecords,
            zHeight=options.zHeight,
            amp=options.amp,
        )

    runStartMs = float(h.t)

    runEndMs = getRunEndTime(
        options=options,
        requestedRunT=options.dcRunT,
        runStartMs=runStartMs,
    )

    # -------------------------------------------------------------------------
    # Save extracellular geometry metadata
    # -------------------------------------------------------------------------
    stimulation.saveExtracellularGeometry(
        fiberRecords=fiberRecords,
        outDir=simDir,
    )

    # -------------------------------------------------------------------------
    # Logger configuration
    # -------------------------------------------------------------------------
    denseSampleDt = getDenseSampleDt(options)

    loggerConfig = checkpoint.VariableLoggerConfig(
        sparseSampleDt=options.sparseSampleDt,
        denseSampleDt=denseSampleDt,

        denseBeforeMs=options.denseBeforeMs,
        denseAfterMs=options.denseAfterMs,
        denseEventTimes=[],

        # For the explicit-recorder version, DC should usually be sparse unless
        # you intentionally want a fixed dense phase at the beginning of each
        # checkpoint window. Threshold-triggered dense replay is a separate
        # two-pass workflow.
        densePhaseDurationMs=getattr(options, "dcDensePhaseDurationMs", None),
        splitDenseSparseChunks=(
            getattr(options, "dcDensePhaseDurationMs", None) is not None
        ),
        includeDenseSparseBoundary=True,

        thresholdEnabled=True,
        thresholdValue=-15.0,
        thresholdDirection="up",
        thresholdColumnSubstring="_Vm_mV",
    )

    # -------------------------------------------------------------------------
    # Recorder site selection
    # -------------------------------------------------------------------------
    monitorConfig = stimulation.makeDcMonitorConfig(
        fiberRecords=fiberRecords,
        nRightNodes=5,
    )

    stimulation.printMonitorConfigSummary(
        fiberRecords=fiberRecords,
        monitorConfig=monitorConfig,
        title="DC checkpoint recorder selection:",
    )

    watchSpecs = checkpoint.makeWatchSpecs(
        fiberRecords=fiberRecords,
        monitorConfig=monitorConfig,
    )

    # -------------------------------------------------------------------------
    # Checkpoint schedule
    # -------------------------------------------------------------------------
    checkpointEndTimes = stimulation.makePeriodicCheckpointEndTimes(
        runStartT=runStartMs,
        runEndT=runEndMs,
        checkpointPeriod=options.dcCheckpointT,
    )

    print("\nDC checkpoint settings:")
    print(f"  run start:           {runStartMs} ms")
    print(f"  run end:             {runEndMs} ms")
    print(f"  model dt:            {options.dt} ms")
    print(f"  dense sample dt:     {loggerConfig.denseSampleDt} ms")
    print(f"  sparse sample dt:    {loggerConfig.sparseSampleDt} ms")
    print(f"  checkpoint period:   {options.dcCheckpointT} ms")
    print(f"  threshold enabled:   {loggerConfig.thresholdEnabled}")
    print(f"  threshold value:     {loggerConfig.thresholdValue} mV")
    print(f"  dense phase:         {loggerConfig.densePhaseDurationMs} ms")
    print(f"  split chunks:        {loggerConfig.splitDenseSparseChunks}")
    print(f"  output directory:    {checkpointDir}")
    print(f"  checkpoint count:    {len(checkpointEndTimes)}")

    if len(checkpointEndTimes) > 0:
        print(f"  first checkpoints:   {checkpointEndTimes[:10]}")
        print(f"  last checkpoints:    {checkpointEndTimes[-10:]}")

    # -------------------------------------------------------------------------
    # Optional initial state-only checkpoint
    # -------------------------------------------------------------------------
    if options.saveInitialCheckpoint:
        checkpoint.saveStateOnlyCheckpoint(
            checkpointIndex=0,
            checkpointTimeMs=float(h.t),
            baseOutdir=checkpointDir,
            loggerConfig=loggerConfig,
            reason="initial_dc_state",
        )

        print(
            f"Saved initial DC state checkpoint at h.t = {float(h.t):.6f} ms",
            flush=True,
        )

    # -------------------------------------------------------------------------
    # Run checkpoint windows
    # -------------------------------------------------------------------------
    chunkStartMs = float(h.t)

    for checkpointIndex, chunkEndMs in enumerate(checkpointEndTimes, start=1):
        chunkEndMs = float(chunkEndMs)
        currentT = float(h.t)

        if chunkEndMs <= currentT + 1e-12:
            raise RuntimeError(
                f"Non-increasing DC checkpoint time at checkpoint_{checkpointIndex:06d}: "
                f"chunkEndMs = {chunkEndMs:.6f} ms, h.t = {currentT:.6f} ms"
            )

        print(
            f"Running checkpoint_{checkpointIndex:06d}: "
            f"{chunkStartMs:.6f} -> {chunkEndMs:.6f} ms",
            flush=True,
        )

        checkpoint.runOneCheckpoint(
            fiberRecords=fiberRecords,
            watchSpecs=watchSpecs,
            checkpointIndex=checkpointIndex,
            chunkStartMs=chunkStartMs,
            chunkEndMs=chunkEndMs,
            baseOutdir=checkpointDir,
            monitorConfig=monitorConfig,
            loggerConfig=loggerConfig,
        )

        chunkStartMs = float(chunkEndMs)

        utils.printDateTime(
            f"Completed checkpoint_{checkpointIndex:06d} at h.t = {float(h.t):.6f} ms",
        )

    print("DC simulation complete.")
    utils.printDateTime("DC simulation complete")


# =============================================================================
# MAIN
# =============================================================================

def main():
    programStartTime = datetime.datetime.now()

    options = SimOptions()
    selection = SimulationSelection()
    
    # options.restartFromSavPath = (
    #     r"C:\GitHub\FiberModeling\NEURON\DC-Model-Comparison\data"
    #     r"\2026-07-14-01-44-48 bellinger2 tigerholm2"
    #     r"\dc\checkpoints\checkpoint_000006"
    # )

    # # Interpret repetitivePulseRunT as duration after the restored state time.
    # options.restartRunTimeMode = "absolute"

    # # Run 3500 ms beyond the restored h.t.
    # options.repetitivePulseRunT = 45000.0

    # # For pulse runs, place the next pulse delay relative to restored h.t.
    # options.restartPulseDelayMode = "relative_to_restore"

    # # Usually safest for restarting a saved pulse experiment.
    # options.restartRestoreOrder = "after_stimulation_setup"

    modelNames = getIncludedModelNames(options)
    expDataPath = utils.makeExperimentPath(
        projectRoot=PROJECT_ROOT,
        programStartTime=programStartTime,
        modelNames=modelNames,
    )

    logPath = expDataPath / "terminal_output.txt"

    with utils.TeeOutput(logPath):
        try:
            print(f"Python script started at {programStartTime}.\n")
            print(f"Experiment output directory: {expDataPath}")
            print(f"Terminal log file: {logPath}")

            expDataPath, loader, fiberRecords = prepareRun(
                options=options,
                programStartTime=programStartTime,
                expDataPath=expDataPath,
            )

            del loader

            if selection.runShortPulse:
                runShortPulseSimulation(
                    fiberRecords=fiberRecords,
                    expDataPath=expDataPath,
                    options=options,
                )

            if selection.runShortDc:
                runShortDcSimulation(
                    fiberRecords=fiberRecords,
                    expDataPath=expDataPath,
                    options=options,
                )

            if selection.runRepetitivePulse:
                runRepetitivePulseSimulation(
                    fiberRecords=fiberRecords,
                    expDataPath=expDataPath,
                    options=options,
                )

            if selection.runDc:
                runDcSimulation(
                    fiberRecords=fiberRecords,
                    expDataPath=expDataPath,
                    options=options,
                )

            utils.printDateTime("Python script ended")

        except Exception:
            print("\nPython script failed. Traceback:", file=sys.stderr)
            traceback.print_exc()
            raise


if __name__ == "__main__":
    main()
