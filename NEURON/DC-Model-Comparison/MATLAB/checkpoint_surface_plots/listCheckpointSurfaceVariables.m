function varTable = listCheckpointSurfaceVariables(rootDir, varargin)
% listCheckpointSurfaceVariables
%
% Lists available Fiber / Variable combinations from checkpoint snapshot CSVs.
%
% Usage:
%   varTable = listCheckpointSurfaceVariables(rootDir)
%
% Output columns:
%   Fiber
%   Variable
%   NCompartments
%   FirstCompartment
%   LastCompartment

p = inputParser;
addRequired(p, "rootDir");
addParameter(p, "RequireComplete", true);
parse(p, rootDir, varargin{:});

checkpointDirs = findCompleteCheckpointDirs(rootDir, ...
    "RequireComplete", p.Results.RequireComplete);

if isempty(checkpointDirs)
    error("No checkpoint snapshot files found under: %s", string(rootDir));
end

% Use the first complete checkpoint as the catalog source.
snapshotFiles = dir(fullfile(checkpointDirs(1), "snapshot_t*.csv"));

if isempty(snapshotFiles)
    error("No snapshot_t*.csv found in: %s", checkpointDirs(1));
end

snapshotPath = fullfile(snapshotFiles(1).folder, snapshotFiles(1).name);
T = readCheckpointSnapshotTable(snapshotPath);

names = string(T.Properties.VariableNames);

fiberList = strings(0, 1);
varList = strings(0, 1);
compList = [];

for k = 1:numel(names)
    info = parseCheckpointColumnName(names(k));

    if ~info.isValid
        continue;
    end

    fiberList(end+1, 1) = info.fiber; %#ok<AGROW>
    varList(end+1, 1) = info.variable; %#ok<AGROW>
    compList(end+1, 1) = info.compartment; %#ok<AGROW>
end

if isempty(fiberList)
    error("No compartment-variable columns were found in snapshot: %s", snapshotPath);
end

pairs = unique([fiberList, varList], "rows");

Fiber = strings(size(pairs, 1), 1);
Variable = strings(size(pairs, 1), 1);
NCompartments = zeros(size(pairs, 1), 1);
FirstCompartment = zeros(size(pairs, 1), 1);
LastCompartment = zeros(size(pairs, 1), 1);

for i = 1:size(pairs, 1)
    thisFiber = pairs(i, 1);
    thisVar = pairs(i, 2);

    mask = fiberList == thisFiber & varList == thisVar;
    comps = unique(compList(mask));

    Fiber(i) = thisFiber;
    Variable(i) = thisVar;
    NCompartments(i) = numel(comps);
    FirstCompartment(i) = min(comps);
    LastCompartment(i) = max(comps);
end

varTable = table(Fiber, Variable, NCompartments, FirstCompartment, LastCompartment);
varTable = sortrows(varTable, ["Fiber", "Variable"]);

end
