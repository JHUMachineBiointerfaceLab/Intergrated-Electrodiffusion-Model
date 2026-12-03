function data = loadNeuronFullStateExport(exportRoot, varargin)
% loadNeuronFullStateExport
%
% Loads the full-state export generated from NEURON .sav checkpoints.
%
% Expected folder:
%
% fullStateExport/
%   compartment_id_map.csv
%   compartment_time_invariant_properties.csv
%   property_classification.csv
%   time_variant_variable_catalog.csv
%   export_manifest.json
%   time_variant_by_variable/
%       v.csv
%       ki.csv
%       ko.csv
%       ...
%
% Usage:
%
%   data = loadNeuronFullStateExport(exportRoot);
%
%   data = loadNeuronFullStateExport(exportRoot, ...
%       "variablesToLoad", ["v", "ki", "ko"]);
%
%   data = loadNeuronFullStateExport(exportRoot, ...
%       "variablesToLoad", "all");
%
% Example:
%
%   exportRoot = "C:\...\dc\fullStateExport";
%   data = loadNeuronFullStateExport(exportRoot, "variablesToLoad", ["v", "ki"]);
%
%   Vm = data.variables.v.values;
%   t = data.variables.v.tMs;
%   compUid = data.variables.v.compUid;

p = inputParser;
addRequired(p, "exportRoot");
addParameter(p, "variablesToLoad", "all");
parse(p, exportRoot, varargin{:});

exportRoot = string(p.Results.exportRoot);
variablesToLoad = p.Results.variablesToLoad;

if ~isfolder(exportRoot)
    error("Export folder does not exist: %s", exportRoot);
end

data = struct();
data.exportRoot = exportRoot;

%% Load manifest if present
manifestPath = fullfile(exportRoot, "export_manifest.json");

if isfile(manifestPath)
    txt = fileread(manifestPath);
    data.manifest = jsondecode(txt);
else
    data.manifest = [];
end

%% Load static/metadata tables
data.compartmentMap = readExportTable( ...
    fullfile(exportRoot, "compartment_id_map.csv") ...
);

data.invariantProperties = readExportTable( ...
    fullfile(exportRoot, "compartment_time_invariant_properties.csv") ...
);

data.propertyClassification = readExportTable( ...
    fullfile(exportRoot, "property_classification.csv") ...
);

data.variableCatalog = readExportTable( ...
    fullfile(exportRoot, "time_variant_variable_catalog.csv") ...
);

%% Decide which variables to load
availableVariables = string(data.variableCatalog.property);

if ischar(variablesToLoad) || isstring(variablesToLoad)
    variablesToLoad = string(variablesToLoad);

    if isscalar(variablesToLoad) && lower(variablesToLoad) == "all"
        selectedVariables = availableVariables;
    else
        selectedVariables = variablesToLoad;
    end
else
    selectedVariables = string(variablesToLoad);
end

missingVariables = setdiff(selectedVariables, availableVariables);

if ~isempty(missingVariables)
    warning("Some requested variables were not found: %s", strjoin(missingVariables, ", "));
end

selectedVariables = intersect(selectedVariables, availableVariables, "stable");

%% Load selected time-varying variables
data.variables = struct();
data.variableNameMap = table();

for k = 1:numel(selectedVariables)
    variableName = selectedVariables(k);

    catalogRow = data.variableCatalog(data.variableCatalog.property == variableName, :);

    if height(catalogRow) ~= 1
        warning("Skipping variable %s because catalog lookup was ambiguous.", variableName);
        continue;
    end

    relativeFile = string(catalogRow.file);
    variablePath = fullfile(exportRoot, relativeFile);

    if ~isfile(variablePath)
        warning("Skipping variable %s because file does not exist: %s", variableName, variablePath);
        continue;
    end

    V = readExportTable(variablePath);

    safeName = matlab.lang.makeValidName(variableName);

    variableData = struct();
    variableData.name = variableName;
    variableData.safeName = string(safeName);
    variableData.file = variablePath;
    variableData.table = V;

    variableData.tMs = V.t_ms;
    variableData.checkpointIndex = V.checkpoint_index;

    compUid = string(V.Properties.VariableNames(3:end));
    variableData.compUid = compUid;

    variableData.values = tableToNumericMatrix(V(:, 3:end));

    variableData.compartmentInfo = alignCompartmentInfo( ...
        data.compartmentMap, ...
        compUid ...
    );

    data.variables.(safeName) = variableData;

    data.variableNameMap = [ ...
        data.variableNameMap; ...
        table(variableName, string(safeName), string(variablePath), ...
        'VariableNames', ["originalName", "safeName", "file"]) ...
    ];
end

end


function T = readExportTable(path)
% Read CSV while preserving original headers.

path = string(path);

if ~isfile(path)
    error("Required file does not exist: %s", path);
end

try
    T = readtable(path, "VariableNamingRule", "preserve");
catch
    T = readtable(path, "PreserveVariableNames", true);
end

% Make common columns easier to access with dot syntax.
T = normalizeCommonColumnNames(T);

end


function T = normalizeCommonColumnNames(T)
% Rename expected columns to dot-accessible names if needed.

names = string(T.Properties.VariableNames);

renamePairs = [
    "t_ms", "t_ms"
    "checkpoint_index", "checkpoint_index"
    "comp_uid", "comp_uid"
    "comp_idx", "comp_idx"
    "xc_um", "xc_um"
    "x0_um", "x0_um"
    "x1_um", "x1_um"
    "fiber", "fiber"
    "property", "property"
    "file", "file"
];

for k = 1:size(renamePairs, 1)
    oldName = renamePairs(k, 1);
    newName = renamePairs(k, 2);

    idx = find(names == oldName, 1);

    if ~isempty(idx)
        T.Properties.VariableNames{idx} = char(newName);
        names(idx) = newName;
    end
end

end


function M = tableToNumericMatrix(T)
% Convert table to numeric matrix. Non-numeric values become NaN.

nRows = height(T);
nCols = width(T);

M = nan(nRows, nCols);

for j = 1:nCols
    col = T{:, j};

    if isnumeric(col)
        M(:, j) = double(col);
    elseif iscell(col)
        for i = 1:nRows
            try
                M(i, j) = str2double(string(col{i}));
            catch
                M(i, j) = NaN;
            end
        end
    else
        try
            M(:, j) = double(col);
        catch
            M(:, j) = str2double(string(col));
        end
    end
end

end


function compInfo = alignCompartmentInfo(compartmentMap, compUid)
% Reorder compartment metadata to match variable matrix columns.

compUid = string(compUid);

if ~any(string(compartmentMap.Properties.VariableNames) == "comp_uid")
    warning("compartmentMap does not contain comp_uid. Returning empty table.");
    compInfo = table();
    return;
end

mapUid = string(compartmentMap.comp_uid);

rowIdx = nan(numel(compUid), 1);

for k = 1:numel(compUid)
    idx = find(mapUid == compUid(k), 1);

    if ~isempty(idx)
        rowIdx(k) = idx;
    end
end

valid = ~isnan(rowIdx);

if ~all(valid)
    warning("Some variable columns were not found in compartmentMap.");
end

compInfo = compartmentMap(rowIdx(valid), :);

end