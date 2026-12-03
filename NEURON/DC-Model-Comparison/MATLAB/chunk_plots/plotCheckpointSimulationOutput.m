function simOut = plotCheckpointSimulationOutput(expDir, simulationName, saveFig, plotOtherVariables, requireCompleteCheckpoints)
% plotCheckpointSimulationOutput
%
% Generic plotter for checkpointed NEURON sparse/dense chunk output.
%
% Supports both older single-chunk files:
%   checkpoint_*/chunk_t00000000_to_t00000500ms.csv
%
% and newer split sparse/dense files:
%   checkpoint_*/chunk_dense_t00000000_to_t00000100ms.csv
%   checkpoint_*/chunk_sparse_t00000100_to_t00000500ms.csv
%
% Expected column names:
%   bellinger_aFiber_comp12_Vm_mV
%   tigerholm_cFiber_comp88_ki_mM
%
% Calcium variables are ignored defensively if present.

    if nargin < 1 || isempty(expDir)
        expDir = uigetdir(pwd, "Select experiment folder");
        if isequal(expDir, 0)
            error("No experiment folder selected.");
        end
    end

    if nargin < 2 || isempty(simulationName)
        simulationName = "dc";
    end

    if nargin < 3 || isempty(saveFig)
        saveFig = false;
    end

    if nargin < 4 || isempty(plotOtherVariables)
        plotOtherVariables = true;
    end

    if nargin < 5 || isempty(requireCompleteCheckpoints)
        requireCompleteCheckpoints = true;
    end

    expDir = string(expDir);
    simulationName = string(simulationName);

    checkpointDir = resolveCheckpointDir(expDir, simulationName);

    manifests = loadCheckpointManifests(checkpointDir);
    chunkFiles = findCheckpointChunkFiles(checkpointDir, manifests, requireCompleteCheckpoints);

    if isempty(chunkFiles)
        error("No checkpoint chunk CSV files found under: %s", checkpointDir);
    end

    fprintf("Loading %d checkpoint chunk file(s) from:\n  %s\n", numel(chunkFiles), checkpointDir);

    data = loadCheckpointChunks(chunkFiles);

    if ~ismember("t_ms", string(data.Properties.VariableNames))
        error("Checkpoint chunk tables must contain a column named t_ms.");
    end

    coverage = summarizeTimeCoverage(data, manifests, chunkFiles);

    fprintf("Loaded time coverage: %.6f to %.6f ms (%.6f s)\n", ...
        coverage.loadedStartMs, coverage.loadedEndMs, coverage.loadedEndMs / 1000);

    if ~isnan(coverage.expectedEndMs)
        fprintf("Expected end time from manifests/chunk metadata: %.6f ms (%.6f s)\n", ...
            coverage.expectedEndMs, coverage.expectedEndMs / 1000);
    end

    if coverage.hasMissingTail
        warning( ...
            "Loaded data ends at %.6f ms, but metadata indicates output should extend to %.6f ms. " + ...
            "This usually means the selected folder is incomplete, some checkpoints were not COMPLETE, or the plotter selected the wrong experiment folder.", ...
            coverage.loadedEndMs, coverage.expectedEndMs);
    end

    t = data.("t_ms");
    varNames = string(data.Properties.VariableNames);
    recInfo = parseCheckpointColumns(varNames);
    recInfo = removeCalciumVariables(recInfo);

    if isempty(recInfo)
        error("No recorded columns matched the expected checkpoint naming pattern after calcium filtering.");
    end

    eventTimes = collectEventTimesFromManifests(manifests);

    vmInfo = recInfo(string({recInfo.variable}) == "Vm_mV");

    if isempty(vmInfo)
        warning("No Vm_mV columns found.");
        vmFig = figure("Name", simulationName + " Vm traces", "Color", "w");
    else
        vmFig = plotCheckpointVmTraces(t, data, vmInfo, simulationName, eventTimes);
    end

    variableFigures = struct();

    if plotOtherVariables
        otherVariables = unique(string({recInfo.variable}), "stable");
        otherVariables = otherVariables(otherVariables ~= "Vm_mV");

        for v = 1:numel(otherVariables)
            variableName = otherVariables(v);
            variableInfo = recInfo(string({recInfo.variable}) == variableName);

            fig = plotCheckpointVariableTraces( ...
                t, data, variableInfo, simulationName, variableName, eventTimes);

            fieldName = matlab.lang.makeValidName(char(variableName));
            variableFigures.(fieldName) = fig;
        end
    end

    chunkSummary = structToTable(chunkFiles);

    simOut = struct();
    simOut.expDir = expDir;
    simOut.simulationName = simulationName;
    simOut.checkpointDir = checkpointDir;
    simOut.chunkFiles = chunkFiles;
    simOut.chunkSummary = chunkSummary;
    simOut.data = data;
    simOut.recInfo = recInfo;
    simOut.vmInfo = vmInfo;
    simOut.manifests = manifests;
    simOut.eventTimes = eventTimes;
    simOut.timeCoverage = coverage;
    simOut.vmFigure = vmFig;
    simOut.variableFigures = variableFigures;

    if saveFig
        saveDir = checkpointDir;

        vmFigPath = fullfile(saveDir, simulationName + "_Vm_plot.png");
        exportgraphics(vmFig, vmFigPath, "Resolution", 300);
        fprintf("Saved figure: %s\n", vmFigPath);
        simOut.vmFigurePath = vmFigPath;

        if plotOtherVariables
            variableNames = fieldnames(variableFigures);
            variableFigurePaths = struct();

            for i = 1:numel(variableNames)
                fieldName = variableNames{i};
                fig = variableFigures.(fieldName);
                figPath = fullfile(saveDir, simulationName + "_" + string(fieldName) + "_plot.png");
                exportgraphics(fig, figPath, "Resolution", 300);
                fprintf("Saved figure: %s\n", figPath);
                variableFigurePaths.(fieldName) = figPath;
            end

            simOut.variableFigurePaths = variableFigurePaths;
        end
    end

end


function checkpointDir = resolveCheckpointDir(expDir, simulationName)
    expDir = string(expDir);
    simulationName = string(simulationName);

    candidates = [
        fullfile(expDir, simulationName, "checkpoints")
        fullfile(expDir, simulationName)
        fullfile(expDir, "checkpoints")
        expDir
    ];

    for i = 1:numel(candidates)
        candidate = candidates(i);

        if isfolder(candidate) && hasCheckpointChunks(candidate)
            checkpointDir = candidate;
            return;
        end
    end

    msg = "Could not find checkpoint chunks. Checked:" + newline + join("  " + candidates, newline);
    error("%s", char(msg));
end


function tf = hasCheckpointChunks(checkpointDir)
    chunkFiles = dir(fullfile(checkpointDir, "checkpoint_*", "chunk*.csv"));
    tf = ~isempty(chunkFiles);
end


function checkpointDirs = findCheckpointDirs(checkpointDir)
    d = dir(fullfile(checkpointDir, "checkpoint_*"));
    d = d([d.isdir]);

    checkpointDirs = struct("path", {}, "name", {}, "index", {}, "isComplete", {});

    for i = 1:numel(d)
        tokens = regexp(d(i).name, "^checkpoint_(?<idx>\d+)$", "names");

        if isempty(tokens)
            continue;
        end

        row.path = string(fullfile(d(i).folder, d(i).name));
        row.name = string(d(i).name);
        row.index = str2double(tokens.idx);
        row.isComplete = isfile(fullfile(row.path, "COMPLETE"));

        checkpointDirs(end + 1) = row; %#ok<AGROW>
    end

    if isempty(checkpointDirs)
        return;
    end

    [~, order] = sort([checkpointDirs.index]);
    checkpointDirs = checkpointDirs(order);
end


function chunkFiles = findCheckpointChunkFiles(checkpointDir, manifests, requireCompleteCheckpoints)
    checkpointDirs = findCheckpointDirs(checkpointDir);

    if isempty(checkpointDirs)
        chunkFiles = struct("path", {}, "checkpointName", {}, "checkpointIndex", {}, ...
            "name", {}, "kind", {}, "startMs", {}, "endMs", {}, "sampleDtMs", {}, ...
            "rowsExpected", {}, "fromManifest", {}, "isComplete", {});
        return;
    end

    completeMask = [checkpointDirs.isComplete];

    if requireCompleteCheckpoints && any(completeMask)
        checkpointDirsToUse = checkpointDirs(completeMask);
        skippedCount = numel(checkpointDirs) - numel(checkpointDirsToUse);

        if skippedCount > 0
            warning("Skipping %d checkpoint folder(s) without COMPLETE markers.", skippedCount);
        end
    else
        checkpointDirsToUse = checkpointDirs;

        if requireCompleteCheckpoints && ~any(completeMask)
            warning("No COMPLETE markers found. Loading all checkpoint folders anyway.");
        end
    end

    manifestByCheckpoint = containers.Map("KeyType", "double", "ValueType", "any");

    for i = 1:numel(manifests)
        manifest = manifests{i};

        if isfield(manifest, "checkpoint_index")
            manifestByCheckpoint(double(manifest.checkpoint_index)) = manifest;
        end
    end

    chunkFiles = struct("path", {}, "checkpointName", {}, "checkpointIndex", {}, ...
        "name", {}, "kind", {}, "startMs", {}, "endMs", {}, "sampleDtMs", {}, ...
        "rowsExpected", {}, "fromManifest", {}, "isComplete", {});

    for i = 1:numel(checkpointDirsToUse)
        ckpt = checkpointDirsToUse(i);

        usedManifest = false;

        if isKey(manifestByCheckpoint, ckpt.index)
            manifest = manifestByCheckpoint(ckpt.index);

            if isfield(manifest, "chunk_files")
                chunkInfo = manifest.chunk_files;

                for j = 1:numel(chunkInfo)
                    fileName = string(chunkInfo(j).file);
                    filePath = string(fullfile(ckpt.path, fileName));

                    if ~isfile(filePath)
                        warning("Manifest listed missing chunk file: %s", filePath);
                        continue;
                    end

                    row = makeChunkFileRow( ...
                        filePath, ...
                        ckpt.name, ...
                        ckpt.index, ...
                        ckpt.isComplete, ...
                        true);

                    if isfield(chunkInfo(j), "kind")
                        row.kind = string(chunkInfo(j).kind);
                    end

                    if isfield(chunkInfo(j), "start_ms")
                        row.startMs = double(chunkInfo(j).start_ms);
                    end

                    if isfield(chunkInfo(j), "end_ms")
                        row.endMs = double(chunkInfo(j).end_ms);
                    end

                    if isfield(chunkInfo(j), "sample_dt_ms")
                        row.sampleDtMs = double(chunkInfo(j).sample_dt_ms);
                    end

                    if isfield(chunkInfo(j), "rows")
                        row.rowsExpected = double(chunkInfo(j).rows);
                    end

                    chunkFiles(end + 1) = row; %#ok<AGROW>
                end

                usedManifest = true;
            end
        end

        if ~usedManifest
            d = dir(fullfile(ckpt.path, "chunk*.csv"));

            for j = 1:numel(d)
                filePath = string(fullfile(d(j).folder, d(j).name));

                row = makeChunkFileRow( ...
                    filePath, ...
                    ckpt.name, ...
                    ckpt.index, ...
                    ckpt.isComplete, ...
                    false);

                chunkFiles(end + 1) = row; %#ok<AGROW>
            end
        end
    end

    if isempty(chunkFiles)
        return;
    end

    chunkFiles = sortChunkFiles(chunkFiles);
end


function row = makeChunkFileRow(filePath, checkpointName, checkpointIndex, isComplete, fromManifest)
    [~, fileName, ext] = fileparts(filePath);
    fullName = string(fileName) + string(ext);

    tokens = regexp(fullName, "^chunk(?:_(?<kind>dense|sparse))?_t(?<start>\d+)_to_t(?<end>\d+)ms\.csv$", "names");

    row.path = string(filePath);
    row.checkpointName = string(checkpointName);
    row.checkpointIndex = double(checkpointIndex);
    row.name = fullName;
    row.kind = "mixed";
    row.startMs = NaN;
    row.endMs = NaN;
    row.sampleDtMs = NaN;
    row.rowsExpected = NaN;
    row.fromManifest = logical(fromManifest);
    row.isComplete = logical(isComplete);

    if ~isempty(tokens)
        if isfield(tokens, "kind") && ~isempty(tokens.kind)
            row.kind = string(tokens.kind);
        end

        row.startMs = str2double(tokens.start);
        row.endMs = str2double(tokens.end);
    end
end


function chunkFiles = sortChunkFiles(chunkFiles)
    checkpointIdx = [chunkFiles.checkpointIndex]';
    startMs = [chunkFiles.startMs]';
    endMs = [chunkFiles.endMs]';
    kindRank = zeros(numel(chunkFiles), 1);

    for i = 1:numel(chunkFiles)
        kind = string(chunkFiles(i).kind);

        if kind == "dense"
            kindRank(i) = 0;
        elseif kind == "sparse"
            kindRank(i) = 1;
        else
            kindRank(i) = 2;
        end

        if isnan(startMs(i))
            startMs(i) = inf;
        end

        if isnan(endMs(i))
            endMs(i) = inf;
        end
    end

    filePath = string({chunkFiles.path})';

    sortTable = table(checkpointIdx, startMs, kindRank, endMs, filePath);
    [~, order] = sortrows(sortTable, ["checkpointIdx", "startMs", "kindRank", "endMs", "filePath"]);

    chunkFiles = chunkFiles(order);
end


function data = loadCheckpointChunks(chunkFiles)
    tables = {};
    referenceNames = string.empty;
    emptyChunkCount = 0;

    for i = 1:numel(chunkFiles)
        thisTable = readtable(chunkFiles(i).path, "VariableNamingRule", "preserve");
        thisNames = string(thisTable.Properties.VariableNames);

        if isempty(referenceNames)
            referenceNames = thisNames;
        else
            if ~isequal(thisNames, referenceNames)
                error("Chunk file has different columns than the first chunk: %s", chunkFiles(i).path);
            end
        end

        if height(thisTable) == 0
            emptyChunkCount = emptyChunkCount + 1;
            warning("Chunk file has no data rows and will be skipped: %s", chunkFiles(i).path);
            continue;
        end

        tables{end + 1, 1} = thisTable; %#ok<AGROW>
    end

    if emptyChunkCount > 0
        warning("Skipped %d empty checkpoint chunk file(s).", emptyChunkCount);
    end

    if isempty(tables)
        error("All checkpoint chunk files were empty. The simulation may have completed checkpoints without recording vector data.");
    end

    data = tables{1};

    for i = 2:numel(tables)
        data = [data; tables{i}]; %#ok<AGROW>
    end

    if ~ismember("t_ms", string(data.Properties.VariableNames))
        return;
    end

    if height(data) == 0
        return;
    end

    t = data.("t_ms");

    % Remove duplicate boundary rows using rounded time keys, because dense and
    % sparse chunks intentionally share the boundary time.
    tKey = round(t, 9);
    [~, uniqueIdx] = unique(tKey, "stable");

    if numel(uniqueIdx) < height(data)
        data = data(uniqueIdx, :);
    end

    [~, order] = sort(data.("t_ms"));
    data = data(order, :);
end


function manifests = loadCheckpointManifests(checkpointDir)
    d = dir(fullfile(checkpointDir, "checkpoint_*", "checkpoint_*.json"));
    manifests = cell(numel(d), 1);

    for i = 1:numel(d)
        jsonPath = fullfile(d(i).folder, d(i).name);
        text = fileread(jsonPath);
        manifests{i} = jsondecode(text);
    end

    manifests = sortManifests(manifests);
end


function manifests = sortManifests(manifests)
    if isempty(manifests)
        return;
    end

    idx = NaN(numel(manifests), 1);

    for i = 1:numel(manifests)
        if isfield(manifests{i}, "checkpoint_index")
            idx(i) = double(manifests{i}.checkpoint_index);
        else
            idx(i) = inf;
        end
    end

    [~, order] = sort(idx);
    manifests = manifests(order);
end


function eventTimes = collectEventTimesFromManifests(manifests)
    eventTimes = [];

    for i = 1:numel(manifests)
        manifest = manifests{i};

        if isfield(manifest, "logger_config")
            loggerConfig = manifest.logger_config;

            if isfield(loggerConfig, "dense_event_times_ms")
                eventTimes = appendNumericValues(eventTimes, loggerConfig.dense_event_times_ms);
            end
        end

        if isfield(manifest, "detected_threshold_event_times_ms")
            eventTimes = appendNumericValues(eventTimes, manifest.detected_threshold_event_times_ms);
        end
    end

    eventTimes = eventTimes(~isnan(eventTimes));

    if isempty(eventTimes)
        return;
    end

    eventTimes = unique(eventTimes(:));
end


function coverage = summarizeTimeCoverage(data, manifests, chunkFiles)
    coverage = struct();

    if height(data) == 0 || ~ismember("t_ms", string(data.Properties.VariableNames))
        coverage.loadedStartMs = NaN;
        coverage.loadedEndMs = NaN;
    else
        t = data.("t_ms");
        coverage.loadedStartMs = min(t);
        coverage.loadedEndMs = max(t);
    end

    expectedVals = [];

    if ~isempty(chunkFiles)
        endVals = [chunkFiles.endMs];
        expectedVals = appendNumericValues(expectedVals, endVals(~isnan(endVals))');
    end

    for i = 1:numel(manifests)
        manifest = manifests{i};

        if isfield(manifest, "t_ms_actual")
            expectedVals = appendNumericValues(expectedVals, manifest.t_ms_actual);
        end

        if isfield(manifest, "chunk_end_ms_requested")
            expectedVals = appendNumericValues(expectedVals, manifest.chunk_end_ms_requested);
        end

        if isfield(manifest, "chunk_files")
            cf = manifest.chunk_files;

            for j = 1:numel(cf)
                if isfield(cf(j), "end_ms")
                    expectedVals = appendNumericValues(expectedVals, cf(j).end_ms);
                end
            end
        end
    end

    if isempty(expectedVals)
        coverage.expectedEndMs = NaN;
    else
        coverage.expectedEndMs = max(expectedVals);
    end

    if isnan(coverage.loadedEndMs) || isnan(coverage.expectedEndMs)
        coverage.hasMissingTail = false;
        coverage.missingTailMs = NaN;
    else
        coverage.missingTailMs = coverage.expectedEndMs - coverage.loadedEndMs;
        coverage.hasMissingTail = coverage.missingTailMs > 1e-6;
    end
end


function out = appendNumericValues(out, value)
    vals = toNumericColumn(value);

    if isempty(vals)
        return;
    end

    out = [out; vals(:)]; %#ok<AGROW>
end


function vals = toNumericColumn(value)
    vals = [];

    if isempty(value)
        return;
    end

    try
        vals = double(value(:));
    catch
        return;
    end

    vals = vals(~isnan(vals));
end


function recInfo = parseCheckpointColumns(varNames)
    recInfo = struct("columnName", {}, "fiber", {}, "compIdx", {}, "variable", {});
    pattern = "^(?<fiber>.+)_comp(?<compIdx>\d+)_(?<variable>.+)$";

    for i = 1:numel(varNames)
        colName = varNames(i);

        if colName == "t_ms"
            continue;
        end

        tokens = regexp(colName, pattern, "names");

        if isempty(tokens)
            warning("Skipping unrecognized checkpoint column name: %s", colName);
            continue;
        end

        r.columnName = char(colName);
        r.fiber = tokens.fiber;
        r.compIdx = str2double(tokens.compIdx);
        r.variable = tokens.variable;

        recInfo(end + 1) = r; %#ok<AGROW>
    end
end


function recInfo = removeCalciumVariables(recInfo)
    if isempty(recInfo)
        return;
    end

    variableNames = string({recInfo.variable});

    isCalcium = contains(variableNames, "cai", "IgnoreCase", true) | ...
                contains(variableNames, "cao", "IgnoreCase", true) | ...
                contains(variableNames, "ca_", "IgnoreCase", true) | ...
                strcmpi(variableNames, "ca_mM");

    recInfo = recInfo(~isCalcium);
end


function fig = plotCheckpointVmTraces(t, data, vmInfo, simulationName, eventTimes)
    figTitle = simulationName + " checkpoint Vm traces";
    fig = figure("Name", figTitle, "Color", "w");

    fiberNames = unique(string({vmInfo.fiber}), "stable");
    tl = tiledlayout(numel(fiberNames), 1, "TileSpacing", "compact", "Padding", "compact");

    axList = gobjects(numel(fiberNames), 1);

    for f = 1:numel(fiberNames)
        fiberName = fiberNames(f);
        ax = nexttile;
        axList(f) = ax;
        hold(ax, "on");

        idx = find(string({vmInfo.fiber}) == fiberName);
        [~, sortIdx] = sort([vmInfo(idx).compIdx]);
        idx = idx(sortIdx);

        nTraces = numel(idx);

        if nTraces > 0
            colororder(ax, flip(turbo(nTraces)));
        end

        for q = 1:nTraces
            r = vmInfo(idx(q));
            y = data.(r.columnName);

            plot(ax, t, y, "LineWidth", 1.0, ...
                "DisplayName", sprintf("comp %d", r.compIdx));
        end

        addEventLines(ax, eventTimes);

        xlabel(ax, "Time (ms)");
        ylabel(ax, "Vm (mV)");
        title(ax, strrep(fiberName, "_", "\_"), "Interpreter", "tex");
        legend(ax, "Location", "bestoutside");
        grid(ax, "on");
        box(ax, "off");
    end

    linkaxes(axList, "x");
    title(tl, strrep(figTitle, "_", "\_"), "Interpreter", "tex");
end


function fig = plotCheckpointVariableTraces(t, data, variableInfo, simulationName, variableName, eventTimes)
    figTitle = simulationName + " checkpoint " + variableName + " traces";
    fig = figure("Name", figTitle, "Color", "w");

    fiberNames = unique(string({variableInfo.fiber}), "stable");
    tl = tiledlayout(numel(fiberNames), 1, "TileSpacing", "compact", "Padding", "compact");

    axList = gobjects(numel(fiberNames), 1);

    for f = 1:numel(fiberNames)
        fiberName = fiberNames(f);
        ax = nexttile;
        axList(f) = ax;
        hold(ax, "on");

        idx = find(string({variableInfo.fiber}) == fiberName);
        [~, sortIdx] = sort([variableInfo(idx).compIdx]);
        idx = idx(sortIdx);

        nTraces = numel(idx);

        if nTraces > 0
            colororder(ax, flip(turbo(nTraces)));
        end

        for q = 1:nTraces
            r = variableInfo(idx(q));
            y = data.(r.columnName);

            plot(ax, t, y, "LineWidth", 1.0, ...
                "DisplayName", sprintf("comp %d", r.compIdx));
        end

        addEventLines(ax, eventTimes);

        xlabel(ax, "Time (ms)");
        ylabel(ax, strrep(variableName, "_", "\_"));
        title(ax, sprintf("%s, %s", strrep(fiberName, "_", "\_"), strrep(variableName, "_", "\_")), ...
            "Interpreter", "tex");
        legend(ax, "Location", "bestoutside");
        grid(ax, "on");
        box(ax, "off");
    end

    linkaxes(axList, "x");
    title(tl, strrep(figTitle, "_", "\_"), "Interpreter", "tex");
end


function addEventLines(ax, eventTimes)
    if isempty(eventTimes)
        return;
    end

    xLimits = xlim(ax);
    visibleEvents = eventTimes(eventTimes >= xLimits(1) & eventTimes <= xLimits(2));

    maxEventLines = 200;

    if numel(visibleEvents) > maxEventLines
        warning("Skipping event x-lines because there are %d visible events.", numel(visibleEvents));
        return;
    end

    for i = 1:numel(visibleEvents)
        xline(ax, visibleEvents(i), ":", "HandleVisibility", "off");
    end
end


function t = structToTable(s)
    if isempty(s)
        t = table();
        return;
    end

    t = struct2table(s);
end
