function results = plotShortPulseMiddleCompGates_v3(inputPath, varargin)
% plotShortPulseMiddleCompGates
% Plot short-pulse channel-state traces at the middle compartment of each fiber.
%
% The function reads:
%   short_pulse_vm.csv
%   short_pulse_sites.csv
%
% It obtains middleCompIdx separately for every fiber from
% short_pulse_sites.csv. It then creates one figure per mechanism. Within each
% mechanism figure, each fiber that contains the mechanism is shown in its own
% tile, with all saved STATE variables for that mechanism overlaid.
%
% BASIC USE
%   plotShortPulseMiddleCompGates
%       Opens a dialog to select short_pulse_vm.csv.
%
%   plotShortPulseMiddleCompGates(csvPath)
%       Loads a specific short_pulse_vm.csv file.
%
%   plotShortPulseMiddleCompGates(experimentDirectory)
%       Searches recursively for the most recently modified
%       short_pulse_vm.csv.
%
% NAME-VALUE OPTIONS
%   'Fibers'
%       Fiber labels to include. Default: all fibers in short_pulse_sites.csv.
%
%   'Mechanisms'
%       Mechanism names to include. Default: all discovered mechanisms.
%
%   'TimeWindow'
%       [start end] in ms. Default: full saved range.
%
%   'Visible'
%       'on' or 'off'. Default: 'on'.
%
%   'SaveFigures'
%       true or false. Default: false.
%
%   'OutputDirectory'
%       Directory for PNG and FIG output. Default:
%       <shortPulse directory>/middle_comp_gating_plots
%
%   'KnownMechanismNames'
%       Optional exact mechanism names used to disambiguate mechanism/state
%       parsing when either name contains underscores.
%
%       Without this option, the function assumes the final underscore-
%       separated token is the state name. For array states ending in a
%       numeric index, the final two tokens are treated as the state name.
%
% EXAMPLES
%   plotShortPulseMiddleCompGates(runDirectory);
%
%   plotShortPulseMiddleCompGates(runDirectory, ...
%       'TimeWindow', [0 10], ...
%       'SaveFigures', true);
%
%   plotShortPulseMiddleCompGates(runDirectory, ...
%       'Fibers', ["bellinger2_aFiber", "tigerholm2_cFiber"], ...
%       'Mechanisms', ["nav1p8", "kdrTiger"]);
%
%   % Use exact names when mechanism names contain underscores:
%   plotShortPulseMiddleCompGates(runDirectory, ...
%       'KnownMechanismNames', ...
%       ["tigerholm_nattxs", "nav1p8", "nav1p9", "kdrTiger"]);
%
% OUTPUT
%   results.csvPath
%   results.sitePath
%   results.metadata
%   results.figureHandles
%   results.outputDirectory
%
% -------------------------------------------------------------------------

    if nargin < 1
        inputPath = [];
    end

    fprintf('Using plotShortPulseMiddleCompGates_v3.m\n');

    parser = inputParser;
    parser.FunctionName = mfilename;

    addParameter(parser, 'Fibers', strings(0, 1), @isTextCollection);
    addParameter(parser, 'Mechanisms', strings(0, 1), @isTextCollection);
    addParameter(parser, 'KnownMechanismNames', strings(0, 1), ...
        @isTextCollection);
    addParameter(parser, 'TimeWindow', [], ...
        @(x) isempty(x) || (isnumeric(x) && numel(x) == 2));
    addParameter(parser, 'Visible', 'on', ...
        @(x) any(strcmpi(string(x), ["on", "off"])));
    addParameter(parser, 'SaveFigures', false, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'OutputDirectory', '', ...
        @(x) ischar(x) || (isstring(x) && isscalar(x)));

    parse(parser, varargin{:});
    options = parser.Results;

    options.Fibers = string(options.Fibers(:));
    options.Mechanisms = string(options.Mechanisms(:));
    options.KnownMechanismNames = ...
        string(options.KnownMechanismNames(:));
    options.Visible = char(lower(string(options.Visible)));
    options.OutputDirectory = string(options.OutputDirectory);

    csvPath = resolveShortPulseCsv(inputPath);
    shortPulseDirectory = string(fileparts(csvPath));
    sitePath = fullfile(shortPulseDirectory, "short_pulse_sites.csv");

    if ~isfile(sitePath)
        error([ ...
            'The required site file was not found:\n  %s\n' ...
            'It is needed to determine middleCompIdx for each fiber.' ...
        ], sitePath);
    end

    fprintf('Loading short-pulse output:\n  %s\n', csvPath);
    fprintf('Loading short-pulse sites:\n  %s\n', sitePath);

    dataTable = readPreservingNames(csvPath);
    siteTable = readPreservingNames(sitePath);

    requiredSiteColumns = ["fiber", "middleCompIdx"];

    if ~all(ismember( ...
            requiredSiteColumns, ...
            string(siteTable.Properties.VariableNames)))
        error( ...
            'short_pulse_sites.csv must contain fiber and middleCompIdx.');
    end

    variableNames = string(dataTable.Properties.VariableNames);
    timeColumnIndex = find(variableNames == "t_ms", 1);

    if isempty(timeColumnIndex)
        error('The short-pulse CSV does not contain the required t_ms column.');
    end

    metadata = buildMiddleCompMetadata( ...
        variableNames, ...
        siteTable, ...
        options.KnownMechanismNames);

    if isempty(metadata)
        error([ ...
            'No middle-compartment state columns were found. Confirm that ' ...
            'the updated short-pulse Python recorder generated _state columns.' ...
        ]);
    end

    metadata = filterMetadata(metadata, options);

    if isempty(metadata)
        error('No middle-compartment state traces matched the requested filters.');
    end

    timeMs = double(dataTable{:, timeColumnIndex});
    keepTime = isfinite(timeMs);

    if ~isempty(options.TimeWindow)
        timeWindow = sort(double(options.TimeWindow(:).'));

        keepTime = keepTime & ...
            timeMs >= timeWindow(1) & ...
            timeMs <= timeWindow(2);
    end

    if ~any(keepTime)
        error('No samples remain after applying the requested TimeWindow.');
    end

    timeToPlot = timeMs(keepTime);

    if options.OutputDirectory == ""
        outputDirectory = fullfile( ...
            shortPulseDirectory, ...
            "middle_comp_gating_plots");
    else
        outputDirectory = options.OutputDirectory;
    end

    if options.SaveFigures && ~isfolder(outputDirectory)
        mkdir(outputDirectory);
    end

    mechanisms = sort(unique(metadata.Mechanism, 'stable'));
    figureHandles = gobjects(0);

    fprintf('\nMiddle-compartment channel states:\n');

    for mechanismIndex = 1:numel(mechanisms)
        mechanismName = mechanisms(mechanismIndex);
        mechanismRows = metadata(metadata.Mechanism == mechanismName, :);

        fibers = unique(mechanismRows.Fiber, 'stable');
        numberOfFibers = numel(fibers);

        fprintf('  %s: %d fiber(s), %d trace(s)\n', ...
            mechanismName, numberOfFibers, height(mechanismRows));

        numberOfColumns = min(2, numberOfFibers);
        numberOfRows = ceil(numberOfFibers / numberOfColumns);

        figureName = sprintf('%s middle-compartment gates', mechanismName);

        fig = figure( ...
            'Name', figureName, ...
            'NumberTitle', 'off', ...
            'Visible', options.Visible, ...
            'Color', 'w', ...
            'Position', [100, 100, ...
                750 * numberOfColumns, ...
                max(450, 420 * numberOfRows)]);

        layout = tiledlayout( ...
            fig, numberOfRows, numberOfColumns, ...
            'TileSpacing', 'compact', ...
            'Padding', 'compact');

        title(layout, sprintf( ...
            '%s: middle-compartment channel states', ...
            mechanismName), ...
            'Interpreter', 'none');

        for fiberIndex = 1:numberOfFibers
            fiberName = fibers(fiberIndex);
            fiberRows = mechanismRows( ...
                mechanismRows.Fiber == fiberName, :);

            % Sort state labels to produce a repeatable legend order.
            [~, sortOrder] = sort(lower(fiberRows.State));
            fiberRows = fiberRows(sortOrder, :);

            ax = nexttile(layout);
            hold(ax, 'on');

            lineHandles = gobjects(height(fiberRows), 1);

            for stateIndex = 1:height(fiberRows)
                columnIndex = fiberRows.ColumnIndex(stateIndex);
                stateValues = double(dataTable{keepTime, columnIndex});

                lineHandles(stateIndex) = plot( ...
                    ax, timeToPlot, stateValues, ...
                    'LineWidth', 1.25);
            end

            grid(ax, 'on');
            box(ax, 'on');
            xlabel(ax, 'Time (ms)');
            ylabel(ax, 'State value');

            compartmentId = unique(fiberRows.MiddleCompIdx);

            title(ax, sprintf( ...
                '%s, comp %d', ...
                fiberName, compartmentId(1)), ...
                'Interpreter', 'none');

            legend( ...
                ax, ...
                lineHandles, ...
                cellstr(fiberRows.State), ...
                'Interpreter', 'none', ...
                'Location', 'best');

            if ~isempty(timeToPlot)
                xlim(ax, [timeToPlot(1), timeToPlot(end)]);
            end
        end

        figureHandles(end + 1, 1) = fig; %#ok<AGROW>

        if options.SaveFigures
            baseName = sprintf( ...
                '%s_middle_comp_gates', ...
                makeSafeFilename(mechanismName));

            pngPath = fullfile(outputDirectory, baseName + ".png");
            figPath = fullfile(outputDirectory, baseName + ".fig");

            exportgraphics(fig, pngPath, 'Resolution', 300);
            savefig(fig, figPath);

            fprintf('    saved:\n      %s\n', pngPath);
        end
    end

    results = struct();
    results.csvPath = string(csvPath);
    results.sitePath = string(sitePath);
    results.metadata = metadata;
    results.figureHandles = figureHandles;
    results.outputDirectory = outputDirectory;

    fprintf('\nCreated %d mechanism figure(s).\n', numel(figureHandles));

    if options.SaveFigures
        fprintf('Figure output directory:\n  %s\n', outputDirectory);
    end
end


% =========================================================================
% LOCAL FUNCTIONS
% =========================================================================

function tf = isTextCollection(value)
    tf = ischar(value) || isstring(value) || iscellstr(value);
end


function csvPath = resolveShortPulseCsv(inputPath)
    if isempty(inputPath) || strlength(string(inputPath)) == 0
        [fileName, folderName] = uigetfile( ...
            {'*.csv', 'CSV files (*.csv)'}, ...
            'Select short_pulse_vm.csv');

        if isequal(fileName, 0)
            error('No short-pulse CSV file was selected.');
        end

        csvPath = fullfile(folderName, fileName);
        return;
    end

    inputPath = char(string(inputPath));

    if isfile(inputPath)
        csvPath = inputPath;
        return;
    end

    if ~isfolder(inputPath)
        error('Input path does not exist: %s', inputPath);
    end

    directCandidate = fullfile(inputPath, 'short_pulse_vm.csv');

    if isfile(directCandidate)
        csvPath = directCandidate;
        return;
    end

    candidates = dir(fullfile(inputPath, '**', 'short_pulse_vm.csv'));

    if isempty(candidates)
        error( ...
            'No short_pulse_vm.csv file was found below: %s', ...
            inputPath);
    end

    [~, order] = sort([candidates.datenum], 'descend');
    candidates = candidates(order);

    csvPath = fullfile(candidates(1).folder, candidates(1).name);

    if numel(candidates) > 1
        warning( ...
            ['Multiple short_pulse_vm.csv files were found. ' ...
             'Using the most recently modified file:\n%s'], ...
            csvPath);
    end
end


function tableData = readPreservingNames(path)
    importOptions = detectImportOptions(path, 'Delimiter', ',');

    try
        importOptions.VariableNamingRule = 'preserve';
    catch
    end

    tableData = readtable(path, importOptions);
end


function metadata = buildMiddleCompMetadata(varargin)
    if nargin ~= 3
        error( ...
            'buildMiddleCompMetadata expected 3 inputs but received %d.', ...
            nargin);
    end

    variableNames = varargin{1};
    siteTable = varargin{2};
    knownMechanismNames = varargin{3};

    fiberColumn = string(siteTable.fiber);
    middleCompColumn = double(siteTable.middleCompIdx);

    variableNameList = strings(0, 1);
    fiberList = strings(0, 1);
    middleCompList = zeros(0, 1);
    mechanismList = strings(0, 1);
    stateList = strings(0, 1);
    columnIndexList = zeros(0, 1);

    for siteIndex = 1:height(siteTable)
        fiberName = sanitizeLabel(fiberColumn(siteIndex));
        middleCompIdx = middleCompColumn(siteIndex);

        prefix = fiberName + "_comp" + string(middleCompIdx) + "_";

        matchingColumns = find( ...
            startsWith(variableNames, prefix) & ...
            endsWith(variableNames, "_state"));

        for matchingIndex = 1:numel(matchingColumns)
            columnIndex = matchingColumns(matchingIndex);
            variableName = variableNames(columnIndex);

            descriptor = extractBetween( ...
                variableName, ...
                strlength(prefix) + 1, ...
                strlength(variableName) - strlength("_state"));

            [mechanismName, stateName] = splitMechanismAndState( ...
                descriptor, knownMechanismNames);

            variableNameList(end + 1, 1) = variableName; %#ok<AGROW>
            fiberList(end + 1, 1) = fiberName; %#ok<AGROW>
            middleCompList(end + 1, 1) = middleCompIdx; %#ok<AGROW>
            mechanismList(end + 1, 1) = mechanismName; %#ok<AGROW>
            stateList(end + 1, 1) = stateName; %#ok<AGROW>
            columnIndexList(end + 1, 1) = columnIndex; %#ok<AGROW>
        end
    end

    metadata = table( ...
        variableNameList, ...
        fiberList, ...
        middleCompList, ...
        mechanismList, ...
        stateList, ...
        columnIndexList, ...
        'VariableNames', { ...
            'VariableName', ...
            'Fiber', ...
            'MiddleCompIdx', ...
            'Mechanism', ...
            'State', ...
            'ColumnIndex' ...
        });
end


function [mechanismName, stateName] = splitMechanismAndState( ...
        descriptor, knownMechanismNames)

    descriptor = string(descriptor);

    % Exact mechanism names provide the most reliable interpretation.
    if ~isempty(knownMechanismNames)
        candidateNames = sanitizeMechanismNames(knownMechanismNames);

        % Prefer the longest match so that names such as "na" do not take
        % precedence over a longer mechanism name such as "na_fast".
        [~, order] = sort(strlength(candidateNames), 'descend');
        candidateNames = candidateNames(order);

        for index = 1:numel(candidateNames)
            candidate = candidateNames(index);
            expectedPrefix = candidate + "_";

            if startsWith(descriptor, expectedPrefix)
                mechanismName = candidate;
                stateName = extractAfter(descriptor, strlength(expectedPrefix));
                return;
            end
        end
    end

    tokens = split(descriptor, "_");

    if numel(tokens) < 2
        mechanismName = descriptor;
        stateName = "state";
        warning( ...
            'Could not split mechanism and state from descriptor: %s', ...
            descriptor);
        return;
    end

    % Array states are emitted as stateName_0, stateName_1, etc.
    finalTokenIsIndex = ~isnan(str2double(tokens(end)));

    if finalTokenIsIndex && numel(tokens) >= 3
        mechanismName = join(tokens(1:end-2), "_");
        stateName = join(tokens(end-1:end), "_");
    else
        mechanismName = join(tokens(1:end-1), "_");
        stateName = tokens(end);
    end
end


function cleanNames = sanitizeMechanismNames(names)
    cleanNames = strings(size(names));

    for index = 1:numel(names)
        cleanNames(index) = sanitizeLabel(names(index));
    end
end


function metadata = filterMetadata(metadata, options)
    keep = true(height(metadata), 1);

    if ~isempty(options.Fibers)
        requestedFibers = strings(size(options.Fibers));

        for index = 1:numel(options.Fibers)
            requestedFibers(index) = sanitizeLabel(options.Fibers(index));
        end

        keep = keep & ismember(metadata.Fiber, requestedFibers);
    end

    if ~isempty(options.Mechanisms)
        requestedMechanisms = sanitizeMechanismNames(options.Mechanisms);
        keep = keep & ismember(metadata.Mechanism, requestedMechanisms);
    end

    metadata = metadata(keep, :);
end


function clean = sanitizeLabel(label)
    clean = regexprep(string(label), '[^A-Za-z0-9_]+', '_');
    clean = regexprep(clean, '^_+|_+$', '');

    if clean == ""
        clean = "fiber";
    end
end


function safeName = makeSafeFilename(name)
    safeName = regexprep(string(name), '[^A-Za-z0-9_-]+', '_');
    safeName = regexprep(safeName, '^_+|_+$', '');

    if safeName == ""
        safeName = "mechanism";
    end
end
