function shortPulse = plotShortPulseOutput(expDir, saveFig)
% plotShortPulseOutput
%
% Loads and plots short-pulse Vm output from the Python/NEURON pipeline.
%
% Expected files:
%   expDir/shortPulse/short_pulse_vm.csv
%   expDir/shortPulse/short_pulse_sites.csv
%   expDir/shortPulse/short_pulse_region_sites.csv
%
% Example:
%   expDir = "C:\GitHub\FiberModeling\NEURON\DC-Model-Comparison\data\2026-06-30-18-04-37 bellinger tigerholm";
%   shortPulse = plotShortPulseOutput(expDir);
%
% Optional:
%   shortPulse = plotShortPulseOutput(expDir, true);

    if nargin < 1 || isempty(expDir)
        expDir = uigetdir(pwd, "Select experiment folder");
        if isequal(expDir, 0)
            error("No experiment folder selected.");
        end
    end

    if nargin < 2
        saveFig = false;
    end

    expDir = string(expDir);
    shortPulseDir = fullfile(expDir, "shortPulse");

    vmPath = fullfile(shortPulseDir, "short_pulse_vm.csv");
    sitePath = fullfile(shortPulseDir, "short_pulse_sites.csv");
    regionSitePath = fullfile(shortPulseDir, "short_pulse_region_sites.csv");

    if ~isfile(vmPath)
        error("Could not find short pulse Vm file: %s", vmPath);
    end

    vm = readtable(vmPath, "VariableNamingRule", "preserve");

    if ~ismember("t_ms", string(vm.Properties.VariableNames))
        error("short_pulse_vm.csv must contain a column named t_ms.");
    end

    if isfile(sitePath)
        sites = readtable(sitePath, "VariableNamingRule", "preserve");
    else
        warning("Could not find short pulse site file: %s", sitePath);
        sites = table();
    end

    if isfile(regionSitePath)
        regionSites = readtable(regionSitePath, "VariableNamingRule", "preserve");
    else
        warning("Could not find short pulse region site file: %s", regionSitePath);
        regionSites = table();
    end

    t = vm.("t_ms");
    varNames = string(vm.Properties.VariableNames);
    vmNames = varNames(varNames ~= "t_ms");

    recInfo = parseShortPulseColumns(vmNames);

    if isempty(recInfo)
        error("No Vm columns matched the expected short-pulse naming pattern.");
    end

    namedInfo = recInfo(ismember(string({recInfo.site}), ["injected", "middle", "recording"]));
    % regionInfo = recInfo(string({recInfo.site}) == "region");

    experiment = extractAfter(expDir, "\data\");
    namedFig = plotNamedShortPulseTraces(t, vm, namedInfo, experiment);
    % regionFig = plotRegionShortPulseTraces(t, vm, regionInfo, regionSites);

    shortPulse = struct();
    shortPulse.expDir = expDir;
    shortPulse.shortPulseDir = shortPulseDir;
    shortPulse.vmPath = vmPath;
    shortPulse.sitePath = sitePath;
    % shortPulse.regionSitePath = regionSitePath;
    shortPulse.vm = vm;
    shortPulse.sites = sites;
    % shortPulse.regionSites = regionSites;
    shortPulse.recInfo = recInfo;
    shortPulse.namedInfo = namedInfo;
    % shortPulse.regionInfo = regionInfo;
    shortPulse.namedFigure = namedFig;
    % shortPulse.regionFigure = regionFig;

    if saveFig
        namedFigPath = fullfile(shortPulseDir, "short_pulse_named_vm_plot.png");
        % regionFigPath = fullfile(shortPulseDir, "short_pulse_region_vm_plot.png");

        exportgraphics(namedFig, namedFigPath, "Resolution", 300);
        % exportgraphics(regionFig, regionFigPath, "Resolution", 300);

        fprintf("Saved figure: %s\n", namedFigPath);
        % fprintf("Saved figure: %s\n", regionFigPath);

        shortPulse.namedFigurePath = namedFigPath;
        % shortPulse.regionFigurePath = regionFigPath;
    end

end


function fig = plotNamedShortPulseTraces(t, vm, namedInfo, experiment)

    if isempty(namedInfo)
        warning("No named short-pulse traces found.");
        fig = figure("Name", "Short pulse named Vm traces", "Color", "w");
        return;
    end

    fiberNames = unique(string({namedInfo.fiber}), "stable");

    fig = figure("Name", "Short pulse named Vm traces", "Color", "w");
    tl = tiledlayout(numel(fiberNames), 1, ...
        "TileSpacing", "compact", ...
        "Padding", "compact");

    axList = gobjects(numel(fiberNames), 1);

    for f = 1:numel(fiberNames)
        fiberName = fiberNames(f);

        ax = nexttile;
        axList(f) = ax;
        hold(ax, "on");

        idx = find(string({namedInfo.fiber}) == fiberName);
        nTraces = numel(idx);

        if nTraces > 0
            colororder(ax, flip(turbo(nTraces)));
        end

        for q = 1:nTraces
            r = namedInfo(idx(q));
            y = vm.(r.columnName);

            plot(ax, t, y, "LineWidth", 1.2, ...
                "DisplayName", sprintf("%s, comp %d", r.site, r.compIdx));
        end

        xlabel(ax, "Time (ms)");
        ylabel(ax, "Vm (mV)");
        title(ax, strrep(fiberName, "_", "\_"), "Interpreter", "tex");
        legend(ax, "Location", "best");
        grid(ax, "on");
        box(ax, "off");
    end

    linkaxes(axList, "x");

    title(tl, experiment + ": Short-pulse named membrane potential recordings");

end


function fig = plotRegionShortPulseTraces(t, vm, regionInfo, regionSites)

    if isempty(regionInfo)
        warning("No short-pulse region traces found.");
        fig = figure("Name", "Short pulse region Vm traces", "Color", "w");
        return;
    end

    fiberNames = unique(string({regionInfo.fiber}), "stable");

    fig = figure("Name", "Short pulse region Vm traces", "Color", "w");
    tl = tiledlayout(numel(fiberNames), 1, ...
        "TileSpacing", "compact", ...
        "Padding", "compact");

    axList = gobjects(numel(fiberNames), 1);

    for f = 1:numel(fiberNames)
        fiberName = fiberNames(f);

        ax = nexttile;
        axList(f) = ax;
        hold(ax, "on");

        idx = find(string({regionInfo.fiber}) == fiberName);

        % Sort region traces by regionOrder when the region site table exists.
        if ~isempty(regionSites) && ismember("fiber", string(regionSites.Properties.VariableNames))
            regionRows = regionSites(string(regionSites.("fiber")) == fiberName, :);

            if ~isempty(regionRows) && ismember("regionOrder", string(regionRows.Properties.VariableNames))
                compOrder = regionRows.("compIdx");
                orderedIdx = [];

                for c = 1:numel(compOrder)
                    matchIdx = idx([regionInfo(idx).compIdx] == compOrder(c));
                    orderedIdx = [orderedIdx, matchIdx]; %#ok<AGROW>
                end

                unmatchedIdx = setdiff(idx, orderedIdx, "stable");
                idx = [orderedIdx, unmatchedIdx];
            end
        else
            [~, sortIdx] = sort([regionInfo(idx).compIdx]);
            idx = idx(sortIdx);
        end

        nTraces = numel(idx);

        if nTraces > 0
            colororder(ax, flip(turbo(nTraces)));
        end

        for q = 1:nTraces
            r = regionInfo(idx(q));
            y = vm.(r.columnName);

            displayName = sprintf("comp %d", r.compIdx);

            if ~isempty(regionSites)
                row = findRegionSiteRow(regionSites, fiberName, r.compIdx);
                if ~isempty(row)
                    displayName = sprintf("comp %d, x_c = %.3g um", ...
                        r.compIdx, row.("xc_um"));
                end
            end

            plot(ax, t, y, "LineWidth", 1.0, "DisplayName", displayName);
        end

        xlabel(ax, "Time (ms)");
        ylabel(ax, "Vm (mV)");
        title(ax, sprintf("%s region traces", strrep(fiberName, "_", "\_")), ...
            "Interpreter", "tex");
        legend(ax, "Location", "bestoutside");
        grid(ax, "on");
        box(ax, "off");
    end

    linkaxes(axList, "x");

    title(tl, "Short-pulse local-region membrane potential recordings");

end

function row = findRegionSiteRow(regionSites, fiberName, compIdx)

    row = table();

    if isempty(regionSites)
        return;
    end

    requiredNames = ["fiber", "compIdx"];

    if ~all(ismember(requiredNames, string(regionSites.Properties.VariableNames)))
        return;
    end

    mask = string(regionSites.("fiber")) == string(fiberName) & ...
           regionSites.("compIdx") == compIdx;

    idx = find(mask, 1, "first");

    if ~isempty(idx)
        row = regionSites(idx, :);
    end

end


function recInfo = parseShortPulseColumns(vmNames)
% Parse names like:
%   bellinger_aFiber_injected_comp12_Vm_mV
%   bellinger_aFiber_middle_comp110_Vm_mV
%   bellinger_aFiber_recording_comp208_Vm_mV
%   bellinger_aFiber_region_comp2_Vm_mV
%
% The fiber name can contain underscores. The parser searches from the right.

    recInfo = struct( ...
        "columnName", {}, ...
        "fiber", {}, ...
        "site", {}, ...
        "compIdx", {} ...
    );

    pattern = "^(?<fiber>.+)_(?<site>injected|middle|recording|region)_comp(?<compIdx>\d+)_Vm_mV$";

    for i = 1:numel(vmNames)
        colName = vmNames(i);
        tokens = regexp(colName, pattern, "names");

        if isempty(tokens)
            warning("Skipping unrecognized Vm column name: %s", colName);
            continue;
        end

        r.columnName = char(colName);
        r.fiber = tokens.fiber;
        r.site = tokens.site;
        r.compIdx = str2double(tokens.compIdx);

        recInfo(end + 1) = r; %#ok<AGROW>
    end

end