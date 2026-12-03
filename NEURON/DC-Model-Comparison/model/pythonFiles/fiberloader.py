# -*- coding: utf-8 -*-

from pathlib import Path
from dataclasses import dataclass
from neuron import h
import utils


@dataclass
class FiberModelSpec:
    authorName: str
    fiberTypeLabel: str

    modelFolder: str
    hocFile: str
    templateName: str

    mechanismFolders: tuple[str, ...] | None = None

    acceptsFiberLength: bool = False
    matchFirstFiberLength: bool = False
    
    @property
    def resolvedMechanismFolders(self) -> tuple[str, ...]:
        if self.mechanismFolders is None:
            return (self.modelFolder,)
        return self.mechanismFolders
    
MODEL_SPECS = [
    FiberModelSpec(
        authorName="bellinger",
        fiberTypeLabel="aFiber",
        modelFolder="bellinger",
        hocFile="bellingerFiberBuilder.hoc",
        templateName="AFiberBuilder",
        mechanismFolders=("bellinger",),
        acceptsFiberLength=True,
    ),

    FiberModelSpec(
        authorName="tigerholm",
        fiberTypeLabel="cFiber",
        modelFolder="tigerholm",
        hocFile="tigerholmFiberBuilder.hoc",
        templateName="CFiberBuilder",
        mechanismFolders=("tigerholm",),
        acceptsFiberLength=True,
        matchFirstFiberLength=True,
    ),

    FiberModelSpec(
        authorName="bellinger2",
        fiberTypeLabel="aFiber",
        modelFolder="sharedDyn",
        hocFile="Bellinger2FiberBuilder.hoc",
        templateName="Bellinger2FiberBuilder",
        mechanismFolders=("sharedDyn",),
        acceptsFiberLength=True,
    ),

    FiberModelSpec(
        authorName="tigerholm2",
        fiberTypeLabel="cFiber",
        modelFolder="sharedDyn",
        hocFile="Tigerholm2FiberBuilder.hoc",
        templateName="Tigerholm2FiberBuilder",
        mechanismFolders=("tigerholm", "sharedDyn"),
        acceptsFiberLength=True,
        matchFirstFiberLength=True,
    ),
]


@dataclass
class FiberBuildInput:
    spec: FiberModelSpec
    instanceLabel: str


@dataclass
class FiberRecord:
    fiber: object
    instanceLabel: str
    authorName: str
    fiberTypeLabel: str
    spec: FiberModelSpec


class NEURONFiberLoader:
    """
    Loader/builder for multiple NEURON fiber models.

    Assumed folder structure:

        project/
        |-data/
        |-model/
          |-main.py
          |-python/
          |-neuron/
           |-stimulation/
           |-bellinger/
           |-tigerholm/
           |-sharedDyn/

    modelRoot should point to project/model/neuron.
    """

    _dllLoaded = set()
    _hocLoaded = set()
    _stdRunLoaded = False

    def __init__(self, modelRoot: Path, dt: float):
        self.modelRoot = Path(modelRoot).resolve()
        self.dt = float(dt)
        self.cvode = None

    # ------------------------------------------------------------------
    # NEURON setup
    # ------------------------------------------------------------------

    def setupNeuron(self):
        self.loadStdRun()
        self.setFixedStep(self.dt)

    def loadStdRun(self):
        if NEURONFiberLoader._stdRunLoaded:
            return

        status = h.load_file("stdrun.hoc")

        if status == 0:
            raise RuntimeError("Failed to load stdrun.hoc")

        NEURONFiberLoader._stdRunLoaded = True

    def setFixedStep(self, dt: float):
        h.dt = float(dt)

        self.cvode = h.CVode()
        self.cvode.active(0)

    # ------------------------------------------------------------------
    # Path helpers
    # ------------------------------------------------------------------

    def getFolderPath(self, folderName: str) -> Path:
        folderPath = self.modelRoot / folderName

        if not folderPath.exists():
            raise FileNotFoundError(f"Folder not found: {folderPath}")

        return folderPath

    def getMechanismDllPath(self, folderName: str) -> Path:
        folderPath = self.getFolderPath(folderName)
        dllPath = folderPath / "nrnmech.dll"

        if not dllPath.exists():
            raise FileNotFoundError(
                f"Mechanism DLL not found: {dllPath}\n"
                f"Compile the MOD files in this folder with nrnmkdll first."
            )

        return dllPath

    # ------------------------------------------------------------------
    # Mechanism and HOC loading
    # ------------------------------------------------------------------

    def loadSharedMechanisms(self, folderName: str):
        self.loadMechanismsFromFolder(folderName)
        
    def loadIonHelpers(self):
        helper_path = (
            self.modelRoot
            / "sharedDyn"
            / "ionHelpers.hoc"
        ).resolve()
    
        key = str(helper_path)
    
        if key in NEURONFiberLoader._hocLoaded:
            return
    
        if not helper_path.exists():
            raise FileNotFoundError(
                f"Ion helper HOC file not found: {helper_path}"
            )
    
        status = h.load_file(helper_path.as_posix())
    
        if status == 0:
            raise RuntimeError(
                f"Failed to load ion helper HOC file: {helper_path}"
            )

        NEURONFiberLoader._hocLoaded.add(key)

    def loadMechanismsForSpec(self, spec: FiberModelSpec):
        for mechanismFolder in spec.resolvedMechanismFolders:
            self.loadMechanismsFromFolder(mechanismFolder)

    def loadMechanismsFromFolder(self, folderName: str):
        dllPath = self.getMechanismDllPath(folderName)
        key = str(dllPath.resolve())

        if key in NEURONFiberLoader._dllLoaded:
            return

        status = h.nrn_load_dll(key)

        if status != 1:
            raise RuntimeError(f"Failed to load mechanism DLL: {dllPath}")

        NEURONFiberLoader._dllLoaded.add(key)

    def loadHocForSpec(self, spec: FiberModelSpec):
        hocPath = (self.modelRoot / spec.modelFolder / spec.hocFile).resolve()

        if not hocPath.exists():
            raise FileNotFoundError(f"HOC file not found: {hocPath}")

        key = str(hocPath)

        if key in NEURONFiberLoader._hocLoaded:
            return

        status = h.load_file(hocPath.as_posix())

        if status == 0:
            raise RuntimeError(f"Failed to load HOC file: {hocPath}")

        NEURONFiberLoader._hocLoaded.add(key)

    def loadModel(self, spec: FiberModelSpec):
        self.loadMechanismsForSpec(spec)
    
        # Load ion helper procs for every model, not only sharedDyn.
        # This makes fm_configureIonStyles(), fm_setIonConcs(), etc.
        # available to bellinger, tigerholm, bellinger2, and tigerholm2.
        self.loadIonHelpers()
    
        self.loadHocForSpec(spec)
    
        if not hasattr(h, spec.templateName):
            raise RuntimeError(
                f"HOC template {spec.templateName!r} was not found after loading "
                f"{spec.hocFile!r}."
            )

    # ------------------------------------------------------------------
    # Fiber construction
    # ------------------------------------------------------------------

    def buildFibers(self, fiberInputs: list[FiberBuildInput]) -> list[FiberRecord]:
        fiberRecords = []
        firstFiberLength = None

        for fiberInput in fiberInputs:
            spec = fiberInput.spec

            self.loadModel(spec)

            buildArgs = []

            if spec.matchFirstFiberLength:
                if firstFiberLength is None:
                    raise RuntimeError(
                        f"{fiberInput.instanceLabel} requested matchFirstFiberLength, "
                        f"but no previous fiber has been built."
                    )

                if not spec.acceptsFiberLength:
                    raise RuntimeError(
                        f"{fiberInput.instanceLabel} requested matchFirstFiberLength, "
                        f"but acceptsFiberLength is False."
                    )

                buildArgs.append(firstFiberLength)

            fiber = self.buildFiberFromSpec(spec, buildArgs)
            self.validateFiberInterface(fiber, fiberInput.instanceLabel)

            utils.getCompList(fiber)

            record = FiberRecord(
                fiber=fiber,
                instanceLabel=fiberInput.instanceLabel,
                authorName=spec.authorName,
                fiberTypeLabel=spec.fiberTypeLabel,
                spec=spec,
            )

            fiberRecords.append(record)

            if firstFiberLength is None:
                firstFiberLength = self.getFiberLengthForMatching(fiber)

        return fiberRecords

    def buildFiberFromSpec(self, spec: FiberModelSpec, buildArgs: list):
        template = getattr(h, spec.templateName)
        return template(*buildArgs)

    def getFiberLengthForMatching(self, fiber):
        if not hasattr(fiber, "fiberLength"):
            raise AttributeError(
                "The first fiber does not expose fiberLength, so later fibers "
                "cannot match its length."
            )

        return float(fiber.fiberLength)

    def validateFiberInterface(self, fiber, instanceLabel: str):
        missing = []
    
        for attrName in ["N_comps", "comp", "x0_comp", "x1_comp"]:
            if not hasattr(fiber, attrName):
                missing.append(attrName)
    
        if missing:
            raise AttributeError(
                f"Fiber {instanceLabel!r} is missing required attributes: "
                f"{', '.join(missing)}"
            )
    
        nComps = int(fiber.N_comps)
    
        if nComps <= 0:
            raise ValueError(f"Fiber {instanceLabel!r} has N_comps <= 0")
    
        try:
            sec0 = utils.getCompSection(fiber, 0)
            secLast = utils.getCompSection(fiber, nComps - 1)
    
            _ = sec0(0.5)
            _ = secLast(0.5)
    
        except Exception as exc:
            raise RuntimeError(
                f"Fiber {instanceLabel!r} has comp, but comp[0] or "
                f"comp[N_comps-1] could not be resolved to a Section."
            ) from exc