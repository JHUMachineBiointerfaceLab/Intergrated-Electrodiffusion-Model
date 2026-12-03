function stitched = plotStitchedCheckpointExperiments(expDirs, simulationName, saveFig, plotOtherVariables)
% plotStitchedCheckpointExperiments
%
% Stitch checkpointed output from multiple stopped/restarted NEURON runs.
%
% Example:
%   expDirs = [
%       "C:\GitHub\FiberModeling\NEURON\DC-Model-Comparison\data\2026-07-14-01-44-48 bellinger2 tigerholm2"
%       "C:\GitHub\FiberModeling\NEURON\DC-Model-Comparison\data\2026-07-14-03-12-05 bellinger2 tigerholm2"
%   ];
%
%   stitched = plotStitchedCheckpointExperiments(expDirs, "dc", true, true);
%
% Or:
%   stitched = plotStitchedCheckpointExperiments(expDirs, "repetitivePulse", true, true);

    if nargin < 2 || isempty(simulationName)
        simulationName = "dc";
    end

    if nargin < 3 || isempty(saveFig)
        saveFig = false;
    end

    if nargin < 4 || isempty(plotOtherVariables)
        plotOtherVariables = true;
    end

    expDirs = string(expDirs);
    simulationName = string(simulationName);

    if isempty(expDirs)
        error("expDirs is empty.");
    end

    segmentOutputs = cell(numel(expDirs), 1);
    segmentTables = cell(numel(expDirs), 1);

    fprintf("\nLoading %d experiment segment(s)...\n", numel(expDirs));

    for i = 1:numel(expDirs)
        fprintf("\nSegment %d:\n  %s\n", i, expDirs(i));

        segmentOutputs{i} = plotCheckpointSimulationOutput( ...
            expDirs(i), ...
            simulationName, ...
            false, ...              % do not save individual segment figures
            plotOtherVariables);

        segmentTables{i} = segmentOutputs{i}.data;

        if ~ismember("t_ms", string(segmentTables{i}.Properties.VariableNames))
            error("Segment %d does not contain t_ms.", i);
        end

        fprintf( ...
            "  loaded t = %.6f to %.6f ms, %d rows\n", ...
            min(segmentTables{i}.("t_ms")), ...
            max(segmentTables{i}.("t_ms")), ...
            height(segmentTables{i}) ...
        );
    end

    data = stitchCheckpointTables(segmentTables);

    varNames = string(data.Properties.VariableNames);
    recInfo = parseCheckpointColumnsForStitching(varNames);

    if isempty(recInfo)
        error("No recorded columns matched the expected checkpoint naming pattern.");
    end

    eventTimes = [];

    for i = 1:numel(segmentOutputs)
        if isfield(segmentOutputs{i}, "eventTimes")
            eventTimes = [eventTimes; segmentOutputs{i}.eventTimes(:)]; %#ok<AGROW>
        end
    end

    eventTimes = unique(eventTimes(~isnan(eventTimes)));

    vmInfo = recInfo(string({recInfo.variable}) == "Vm_mV");

    if isempty(vmInfo)
        warning("No Vm_mV columns found.");
        vmFig = figure("Name", simulationName + " stitched Vm traces", "Color", "w");
    else
        vmFig = plotCheckpointVmTracesForStitching( ...
            data.("t_ms"), ...
            data, ...
            vmInfo, ...
            simulationName + " stitched", ...
            eventTimes);
    end

    variableFigures = struct();

    if plotOtherVariables
        otherVariables = unique(string({recInfo.variable}), "stable");
        otherVariables = otherVariables(otherVariables ~= "Vm_mV");

        % Defensively skip calcium if old chunks contain it.
        otherVariables = otherVariables(~contains(otherVariables, "ca", "IgnoreCase", true));

        for v = 1:numel(otherVariables)
            variableName = otherVariables(v);
            variableInfo = recInfo(string({recInfo.variable}) == variableName);

            fig = plotCheckpointVariableTracesForStitching( ...
                data.("t_ms"), ...
                data, ...
                variableInfo, ...
                simulationName + " stitched", ...
                variableName, ...
                eventTimes);

            fieldName = matlab.lang.makeValidName(char(variableName));
            variableFigures.(fieldName) = fig;
        end
    end

    stitched = struct();
    stitched.expDirs = expDirs;
    stitched.simulationName = simulationName;
    stitched.segmentOutputs = segmentOutputs;
    stitched.data = data;
    stitched.recInfo = recInfo;
    stitched.vmInfo = vmInfo;
    stitched.eventTimes = eventTimes;
    stitched.vmFigure = vmFig;
    stitched.variableFigures = variableFigures;

    fprintf("\nStitched output:\n");
    fprintf("  t = %.6f to %.6f ms\n", min(data.("t_ms")), max(data.("t_ms")));
    fprintf("  rows = %d\n", height(data));

    if saveFig
        saveDir = fullfile(expDirs(end), simulationName + "_stitched_plots");
        if ~isfolder(saveDir)
            mkdir(saveDir);
        end

        vmFigPath = fullfile(saveDir, simulationName + "_stitched_Vm_plot.png");
        exportgraphics(vmFig, vmFigPath, "Resolution", 300);
        fprintf("Saved figure: %s\n", vmFigPath);
        stitched.vmFigurePath = vmFigPath;

        variableNames = fieldnames(variableFigures);
        variableFigurePaths = struct();

        for i = 1:numel(variableNames)
            fieldName = variableNames{i};
            fig = variableFigures.(fieldName);
            figPath = fullfile(saveDir, simulationName + "_stitched_" + string(fieldName) + "_plot.png");
            exportgraphics(fig, figPath, "Resolution", 300);
            fprintf("Saved figure: %s\n", figPath);
            variableFigurePaths.(fieldName) = figPath;
        end

        stitched.variableFigurePaths = variableFigurePaths;
    end
end


function data = stitchCheckpointTables(segmentTables)

    data = segmentTables{1};

    for i = 2:numel(segmentTables)
        thisTable = segmentTables{i};

        dataVars = string(data.Properties.VariableNames);
        thisVars = string(thisTable.Properties.VariableNames);

        if ~isequal(dataVars, thisVars)
            error( ...
                "Segment %d has different columns than segment 1.\nMissing from segment %d: %s\nExtra in segment %d: %s", ...
                i, ...
                i, strjoin(setdiff(dataVars, thisVars), ", "), ...
                i, strjoin(setdiff(thisVars, dataVars), ", ") ...
            );
        end

        data = [data; thisTable]; %#ok<AGROW>
    end

    t = data.("t_ms");

    % Sort by time.
    [~, order] = sort(t);
    data = data(order, :);
    t = data.("t_ms");

    % Remove duplicate or near-duplicate restart-boundary rows.
    %
    % Round to 6 decimal places: tolerance is 1e-6 ms.
    % That removes boundary duplicates like 6500.000000 and 6500.000001.
    roundedT = round(t, 6);
    [~, uniqueIdx] = unique(roundedT, "stable");

    if numel(uniqueIdx) < height(data)
        fprintf( ...
            "Removed %d duplicate/near-duplicate time rows at segment boundaries.\n", ...
            height(data) - numel(uniqueIdx) ...
        );

        data = data(uniqueIdx, :);
    end

    % Check for large gaps after stitching.
    t = data.("t_ms");
    dt = diff(t);

    if ~isempty(dt)
        medianDt = median(dt(dt > 0));

        if ~isempty(medianDt)
            gapThreshold = max(10 * medianDt, 10.0);
            gapIdx = find(dt > gapThreshold);

            if ~isempty(gapIdx)
                fprintf("\nPossible gaps detected after stitching:\n");

                for k = 1:numel(gapIdx)
                    idx = gapIdx(k);
                    fprintf( ...
                        "  %.6f -> %.6f ms, gap = %.6f ms\n", ...
                        t(idx), t(idx + 1), t(idx + 1) - t(idx) ...
                    );
                end
            end
        end
    end
end


function recInfo = parseCheckpointColumnsForStitching(varNames)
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

        variableName = string(tokens.variable);

        % Defensive exclusion for old calcium columns.
        if contains(variableName, "ca", "IgnoreCase", true)
            continue;
        end

        r.columnName = char(colName);
        r.fiber = tokens.fiber;
        r.compIdx = str2double(tokens.compIdx);
        r.variable = tokens.variable;

        recInfo(end + 1) = r; %#ok<AGROW>
    end
end


function fig = plotCheckpointVmTracesForStitching(t, data, vmInfo, figLabel, eventTimes)
    figTitle = figLabel + " Vm traces";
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

        addEventLinesForStitching(ax, eventTimes);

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


function fig = plotCheckpointVariableTracesForStitching(t, data, variableInfo, figLabel, variableName, eventTimes)
    figTitle = figLabel + " " + variableName + " traces";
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

        addEventLinesForStitching(ax, eventTimes);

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


function addEventLinesForStitching(ax, eventTimes)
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