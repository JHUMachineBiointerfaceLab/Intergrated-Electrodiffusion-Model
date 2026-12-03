# MATLAB checkpoint surface plotting tools

These MATLAB files build surface plots from human-readable checkpoint snapshot CSV files.

## Expected checkpoint folder layout

```text
checkpointRoot/
  checkpoint_000001/
    COMPLETE
    checkpoint_000001.json
    snapshot_t00001000ms.csv
  checkpoint_000002/
    COMPLETE
    checkpoint_000002.json
    snapshot_t00002000ms.csv
  ...
```

The loader only uses complete checkpoints by default.

## Expected snapshot column format

Columns should look like:

```text
bellinger_aFiber_comp110_Vm_mV
bellinger_aFiber_comp110_ki_mM
tigerholm_cFiber_comp344_Vm_mV
```

The parser expects:

```text
fiberName_comp<compartmentNumber>_variableName
```

## Main workflow

```matlab
checkpointRoot = "C:\path\to\checkpoints";

varTable = listCheckpointSurfaceVariables(checkpointRoot);
disp(varTable);

S = loadCheckpointSurfaceData(checkpointRoot, "bellinger_aFiber", "Vm_mV");

figure;
plotCheckpointSurface(S, "ViewMode", "heatmap");

figure;
plotCheckpointSurface(S, "ViewMode", "surface");
```

## Selecting variables

Use `listCheckpointSurfaceVariables` to see valid combinations.

Examples:

```matlab
S = loadCheckpointSurfaceData(checkpointRoot, "bellinger_aFiber", "Vm_mV");
S = loadCheckpointSurfaceData(checkpointRoot, "bellinger_aFiber", "ko_mM");
S = loadCheckpointSurfaceData(checkpointRoot, "tigerholm_cFiber", "nai_mM");
```

For partial matching:

```matlab
S = loadCheckpointSurfaceData( ...
    checkpointRoot, ...
    "aFiber", ...
    "Vm", ...
    "FiberMatch", "contains", ...
    "VariableMatch", "contains" ...
);
```

## Time axis

`plotCheckpointSurface` flips the y-axis:

```matlab
set(gca, "YDir", "reverse");
```

so time 0 appears at the top in the heatmap-style view.
