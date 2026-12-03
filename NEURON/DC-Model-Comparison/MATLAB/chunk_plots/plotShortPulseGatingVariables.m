function results = plotShortPulseGatingVariables(inputPath, varargin)
% plotShortPulseGatingVariables Plot channel gating/state traces saved by the
% short-pulse NEURON simulation.
%
% The Python short-pulse output stores Vm and channel STATE variables in:
%
%   short_pulse_vm.csv
%
% Channel-state columns have the form:
%
%   <fiber>_comp<id>_<mechanism>_<state>_state
%
% This function discovers those columns automatically. For each fiber, it
% creates paginated figures in which each tile represents one saved channel
% state and the selected compartments are overlaid.
%
% BASIC USE
%   plotShortPulseGatingVariables
%       Opens a file-selection dialog.
%
%   plotShortPulseGatingVariables(csvPath)
%       Loads a specific short_pulse_vm.csv file.
%
%   plotShortPulseGatingVariables(experimentDirectory)
%       Searches recursively below the supplied directory and uses the most
%       recently modified short_pulse_vm.csv file.
%
% NAME-VALUE OPTIONS
%   'Fibers'            String/cell array of fiber labels to include.
%                       Default: all fibers.
%
%   'Compartments'      Numeric vector of compartment IDs to include.
%                       Default: all recorded compartments.
%
%   'GateContains'      String/cell array of case-insensitive text filters
%                       applied to the combined mechanism/state descriptor.
%                       A descriptor is kept if it matches any supplied term.
%                       Default: all states.
%
%   'TimeWindow'        Two-element vector [tStart tEnd] in ms.
%                       Default: full saved time range.
%
%   'MaxTilesPerFigure' Maximum number of channel-state tiles per figure.
%                       Default: 12.
%
%   'Visible'           'on' or 'off'. Default: 'on'.
%
%   'SaveFigures'       true/false. Default: false.
%
%   'OutputDirectory'   Directory for saved PNG and FIG files. When empty,
%                       uses <csv directory>/gating_plots.
%
% EXAMPLES
%   plotShortPulseGatingVariables( ...
%       "C:\project\data\run\shortPulse\short_pulse_vm.csv");
%
%   plotShortPulseGatingVariables(runDirectory, ...
%       'Fibers', "bellinger2_aFiber", ...
%       'Compartments', [1 2 110], ...
%       'GateContains', ["nav" "kdr"], ...
%       'TimeWindow', [0 10], ...
%       'SaveFigures', true);
%
% OUTPUT
%   results.csvPath
%   results.metadata
%   results.figureHandles
%   results.outputDirectory
%
% Notes:
%   * Every NMODL STATE variable saved by the Python recorder is treated as a
%     channel state. The descriptor is retained exactly as encoded in the CSV.
%   * The descriptor is not forcibly split into mechanism and gate names,
%     because either name may itself contain underscores.
%
% -------------------------------------------------------------------------

    if nargin < 1
        inputPath = [];
    end

    parser = inputParser;
    parser.FunctionName = mfilename;

    addParameter(parser, 'Fibers', strings(0, 1), @isTextCollection);
    addParameter(parser, 'Compartments', [], ...
        @(x) isnumeric(x) && isvector(x));
    addParameter(parser, 'GateContains', strings(0, 1), @isTextCollection);
    addParameter(parser, 'TimeWindow', [], ...
        @(x) isempty(x) || (isnumeric(x) && numel(x) == 2));
    addParameter(parser, 'MaxTilesPerFigure', 12, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1);
    addParameter(parser, 'Visible', 'on', ...
        @(x) any(strcmpi(string(x), ["on", "off"])));
    addParameter(parser, 'SaveFigures', false, ...
        @(x) islogical(x) && isscalar(x));
    addParameter(parser, 'OutputDirectory', '', ...
        @(x) ischar(x) || (isstring(x) && isscalar(x)));

    parse(parser, varargin{:});
    options = parser.Results;

    options.Fibers = string(options.Fibers(:));
    options.GateContains = string(options.GateContains(:));
    options.Compartments = unique(double(options.Compartments(:).'));
    options.MaxTilesPerFigure = floor(double(options.MaxTilesPerFigure));
    options.Visible = char(lower(string(options.Visible)));
    options.OutputDirectory = string(options.OutputDirectory);

    csvPath = resolveShortPulseCsv(inputPath);
    csvDirectory = string(fileparts(csvPath));

    fprintf('Loading short-pulse output:\n  %s\n', csvPath);

    importOptions = detectImportOptions(csvPath, 'Delimiter', ',');

    % Preserve the exact Python-generated column names.
    try
        importOptions.VariableNamingRule = 'preserve';
    catch
        % Older MATLAB versions may not expose this property on the import
        % options object. The generated names are valid MATLAB names anyway.
    end

    dataTable = readtable(csvPath, importOptions);
    variableNames = string(dataTable.Properties.VariableNames);

    timeColumnIndex = find(variableNames == "t_ms", 1);

    if isempty(timeColumnIndex)
        error('The file does not contain the required t_ms column.');
    end

    stateMask = endsWith(variableNames, "_state");
    stateColumnIndices = find(stateMask);

    if isempty(stateColumnIndices)
        error([ ...
            'No channel-state columns ending in "_state" were found. ' ...
            'Confirm that the updated Python short-pulse recorder was used.' ...
        ]);
    end

    metadata = parseStateColumnMetadata(variableNames, stateColumnIndices);

    if isempty(metadata)
        error('State columns were found, but none matched the expected naming format.');
    end

    metadata = applyMetadataFilters(metadata, options);

    if isempty(metadata)
        error('No saved channel-state traces matched the requested filters.');
    end

    timeMs = double(dataTable{:, timeColumnIndex});
    timeMask = isfinite(timeMs);

    if ~isempty(options.TimeWindow)
        timeWindow = sort(double(options.TimeWindow(:).'));
        timeMask = timeMask & ...
            timeMs >= timeWindow(1) & ...
            timeMs <= timeWindow(2);
    end

    if ~any(timeMask)
        error('No samples remain after applying the requested TimeWindow.');
    end

    timeToPlot = timeMs(timeMask);

    if options.OutputDirectory == ""
        outputDirectory = fullfile(csvDirectory, "gating_plots");
    else
        outputDirectory = options.OutputDirectory;
    end

    if options.SaveFigures && ~isfolder(outputDirectory)
        mkdir(outputDirectory);
    end

    fibers = unique(metadata.Fiber, 'stable');
    figureHandles = gobjects(0);

    fprintf('\nDiscovered gating/state traces:\n');

    for fiberIndex = 1:numel(fibers)
        fiberName = fibers(fiberIndex);
        fiberMetadata = metadata(metadata.Fiber == fiberName, :);

        compartments = sort(unique(fiberMetadata.Compartment));
        descriptors = unique(fiberMetadata.GateDescriptor, 'stable');
        descriptors = sort(descriptors);

        fprintf('  %s: %d states across %d compartments\n', ...
            fiberName, numel(descriptors), numel(compartments));

        compartmentLabels = makeCompartmentLabels( ...
            csvDirectory, fiberName, compartments);

        numPages = ceil(numel(descriptors) / options.MaxTilesPerFigure);
        compartmentColors = lines(max(numel(compartments), 1));

        for pageIndex = 1:numPages
            firstDescriptorIndex = ...
                (pageIndex - 1) * options.MaxTilesPerFigure + 1;
            lastDescriptorIndex = min( ...
                pageIndex * options.MaxTilesPerFigure, ...
                numel(descriptors));

            pageDescriptors = descriptors( ...
                firstDescriptorIndex:lastDescriptorIndex);

            numTiles = numel(pageDescriptors);
            numColumns = min(3, numTiles);
            numRows = ceil(numTiles / numColumns);

            figureName = sprintf( ...
                '%s gating states, page %d of %d', ...
                fiberName, pageIndex, numPages);

            fig = figure( ...
                'Name', figureName, ...
                'NumberTitle', 'off', ...
                'Visible', options.Visible, ...
                'Color', 'w', ...
                'Position', [100, 80, 1500, max(500, 280 * numRows)]);

            layout = tiledlayout(fig, numRows, numColumns, ...
                'TileSpacing', 'compact', ...
                'Padding', 'compact');

            title(layout, sprintf( ...
                '%s: short-pulse channel states (%d/%d)', ...
                fiberName, pageIndex, numPages), ...
                'Interpreter', 'none');

            firstAxes = gobjects(1);
            dummyLegendHandles = gobjects(numel(compartments), 1);

            for descriptorIndex = 1:numTiles
                descriptor = pageDescriptors(descriptorIndex);
                ax = nexttile(layout);
                hold(ax, 'on');

                if descriptorIndex == 1
                    firstAxes = ax;

                    % Dummy handles provide one consistent compartment legend
                    % even when a state is absent from some compartments.
                    for compartmentIndex = 1:numel(compartments)
                        dummyLegendHandles(compartmentIndex) = plot( ...
                            ax, nan, nan, ...
                            'Color', compartmentColors(compartmentIndex, :), ...
                            'LineWidth', 1.2);
                    end
                end

                descriptorRows = fiberMetadata( ...
                    fiberMetadata.GateDescriptor == descriptor, :);

                for compartmentIndex = 1:numel(compartments)
                    compartmentId = compartments(compartmentIndex);
                    rowIndex = find( ...
                        descriptorRows.Compartment == compartmentId, 1);

                    if isempty(rowIndex)
                        continue;
                    end

                    columnIndex = descriptorRows.ColumnIndex(rowIndex);
                    y = double(dataTable{timeMask, columnIndex});

                    plot(ax, timeToPlot, y, ...
                        'Color', compartmentColors(compartmentIndex, :), ...
                        'LineWidth', 1.0);
                end

                grid(ax, 'on');
                box(ax, 'on');
                xlabel(ax, 'Time (ms)');
                ylabel(ax, 'State value');
                title(ax, descriptor, 'Interpreter', 'none');

                if ~isempty(timeToPlot)
                    xlim(ax, [timeToPlot(1), timeToPlot(end)]);
                end
            end

            if isgraphics(firstAxes)
                legendObject = legend( ...
                    firstAxes, ...
                    dummyLegendHandles, ...
                    cellstr(compartmentLabels), ...
                    'Interpreter', 'none', ...
                    'Location', 'eastoutside');

                % Newer MATLAB releases can place the legend in its own tile.
                try
                    legendObject.Layout.Tile = 'east';
                catch
                    % Retain the eastoutside placement for older releases.
                end
            end

            figureHandles(end + 1, 1) = fig; %#ok<AGROW>

            if options.SaveFigures
                baseName = sprintf( ...
                    '%s_gating_page_%02d', ...
                    makeSafeFilename(fiberName), pageIndex);

                pngPath = fullfile(outputDirectory, baseName + ".png");
                figPath = fullfile(outputDirectory, baseName + ".fig");

                exportgraphics(fig, pngPath, 'Resolution', 300);
                savefig(fig, figPath);

                fprintf('    saved page %d:\n      %s\n', ...
                    pageIndex, pngPath);
            end
        end
    end

    results = struct();
    results.csvPath = string(csvPath);
    results.metadata = metadata;
    results.figureHandles = figureHandles;
    results.outputDirectory = outputDirectory;

    fprintf('\nCreated %d gating-variable figure(s).\n', numel(figureHandles));

    if options.SaveFigures
        fprintf('Figure output directory:\n  %s\n', outputDirectory);
    end
end


% =========================================================================
% LOCAL HELPERS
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


function metadata = parseStateColumnMetadata(variableNames, stateColumnIndices)
    fibers = strings(0, 1);
    compartments = zeros(0, 1);
    descriptors = strings(0, 1);
    fullVariableNames = strings(0, 1);
    validColumnIndices = zeros(0, 1);

    expression = [ ...
        '^(?<fiber>.+)_comp(?<compartment>\d+)_' ...
        '(?<descriptor>.+)_state$' ...
    ];

    for index = 1:numel(stateColumnIndices)
        columnIndex = stateColumnIndices(index);
        variableName = variableNames(columnIndex);

        token = regexp( ...
            char(variableName), ...
            expression, ...
            'names', ...
            'once');

        if isempty(token)
            warning( ...
                'Skipping state column with an unrecognized name: %s', ...
                variableName);
            continue;
        end

        fibers(end + 1, 1) = string(token.fiber); %#ok<AGROW>
        compartments(end + 1, 1) = str2double(token.compartment); %#ok<AGROW>
        descriptors(end + 1, 1) = string(token.descriptor); %#ok<AGROW>
        fullVariableNames(end + 1, 1) = variableName; %#ok<AGROW>
        validColumnIndices(end + 1, 1) = columnIndex; %#ok<AGROW>
    end

    metadata = table( ...
        fullVariableNames, ...
        fibers, ...
        compartments, ...
        descriptors, ...
        validColumnIndices, ...
        'VariableNames', { ...
            'VariableName', ...
            'Fiber', ...
            'Compartment', ...
            'GateDescriptor', ...
            'ColumnIndex' ...
        });
end


function metadata = applyMetadataFilters(metadata, options)
    keep = true(height(metadata), 1);

    if ~isempty(options.Fibers)
        requestedFibers = sanitizeFiberFilter(options.Fibers);
        keep = keep & ismember(metadata.Fiber, requestedFibers);
    end

    if ~isempty(options.Compartments)
        keep = keep & ismember( ...
            metadata.Compartment, ...
            options.Compartments);
    end

    if ~isempty(options.GateContains)
        descriptorMatches = false(height(metadata), 1);

        for filterIndex = 1:numel(options.GateContains)
            term = lower(strtrim(options.GateContains(filterIndex)));

            if term == ""
                continue;
            end

            descriptorMatches = descriptorMatches | ...
                contains(lower(metadata.GateDescriptor), term);
        end

        keep = keep & descriptorMatches;
    end

    metadata = metadata(keep, :);
end


function cleanFibers = sanitizeFiberFilter(fibers)
    cleanFibers = strings(size(fibers));

    for index = 1:numel(fibers)
        cleanFibers(index) = sanitizeLabel(fibers(index));
    end
end


function labels = makeCompartmentLabels(csvDirectory, fiberName, compartments)
    labels = "comp " + string(compartments);
    roleText = strings(size(compartments));

    sitePath = fullfile(csvDirectory, "short_pulse_sites.csv");

    if isfile(sitePath)
        siteTable = readPreservingNames(sitePath);

        if all(ismember( ...
                ["fiber", "injectedCompIdx", "middleCompIdx", ...
                 "recordingCompIdx"], ...
                string(siteTable.Properties.VariableNames)))

            siteFibers = strings(height(siteTable), 1);

            for row = 1:height(siteTable)
                siteFibers(row) = sanitizeLabel(string(siteTable.fiber(row)));
            end

            matchingRow = find(siteFibers == fiberName, 1);

            if ~isempty(matchingRow)
                roleText = addRole( ...
                    roleText, compartments, ...
                    double(siteTable.injectedCompIdx(matchingRow)), ...
                    "injected");

                roleText = addRole( ...
                    roleText, compartments, ...
                    double(siteTable.middleCompIdx(matchingRow)), ...
                    "middle");

                roleText = addRole( ...
                    roleText, compartments, ...
                    double(siteTable.recordingCompIdx(matchingRow)), ...
                    "recording");
            end
        end
    end

    regionPath = fullfile(csvDirectory, "short_pulse_region_sites.csv");

    if isfile(regionPath)
        regionTable = readPreservingNames(regionPath);

        if all(ismember( ...
                ["fiber", "compIdx"], ...
                string(regionTable.Properties.VariableNames)))

            regionFibers = strings(height(regionTable), 1);

            for row = 1:height(regionTable)
                regionFibers(row) = ...
                    sanitizeLabel(string(regionTable.fiber(row)));
            end

            regionCompartments = double( ...
                regionTable.compIdx(regionFibers == fiberName));

            for regionCompartment = reshape(regionCompartments, 1, [])
                roleText = addRole( ...
                    roleText, compartments, ...
                    regionCompartment, "region");
            end
        end
    end

    hasRole = roleText ~= "";
    labels(hasRole) = labels(hasRole) + " (" + roleText(hasRole) + ")";
end


function roleText = addRole(roleText, compartments, compartmentId, roleName)
    index = find(compartments == compartmentId, 1);

    if isempty(index)
        return;
    end

    if roleText(index) == ""
        roleText(index) = roleName;
    elseif ~contains(roleText(index), roleName)
        roleText(index) = roleText(index) + ", " + roleName;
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
        safeName = "fiber";
    end
end
