function S = loadCheckpointSurfaceData(rootDir, fiberName, variableName, varargin)
% loadCheckpointSurfaceData
%
% Builds a time x compartment matrix from checkpoint snapshot CSVs.
%
% Usage:
%   S = loadCheckpointSurfaceData(rootDir, fiberName, variableName)
%
% Example:
%   S = loadCheckpointSurfaceData(rootDir, "bellinger_aFiber", "Vm_mV");
%
% Inputs:
%   rootDir       parent checkpoint directory, or a single checkpoint directory
%   fiberName     e.g. "bellinger_aFiber" or "tigerholm_cFiber"
%   variableName  e.g. "Vm_mV", "ki_mM", "ko_mM", "m_nav1p8"
%
% Name-value options:
%   "RequireComplete" true/false
%   "TimeSource"      "csv" or "json"
%   "FiberMatch"      "exact" or "contains"
%   "VariableMatch"   "exact" or "contains"
%   "CompartmentList" numeric vector; if empty, use all found compartments
%
% Output struct S:
%   S.timesMs
%   S.compartments
%   S.values              rows=time, columns=compartments
%   S.fiberName
%   S.variableName
%   S.columnNames
%   S.checkpointDirs
%   S.snapshotFiles

p = inputParser;
addRequired(p, "rootDir");
addRequired(p, "fiberName");
addRequired(p, "variableName");
addParameter(p, "RequireComplete", true);
addParameter(p, "TimeSource", "csv");
addParameter(p, "FiberMatch", "exact");
addParameter(p, "VariableMatch", "exact");
addParameter(p, "CompartmentList", []);
parse(p, rootDir, fiberName, variableName, varargin{:});

rootDir = string(rootDir);
fiberName = string(fiberName);
variableName = string(variableName);

requireComplete = logical(p.Results.RequireComplete);
timeSource = lower(string(p.Results.TimeSource));
fiberMatch = lower(string(p.Results.FiberMatch));
variableMatch = lower(string(p.Results.VariableMatch));
requestedComps = p.Results.CompartmentList;

checkpointDirs = findCompleteCheckpointDirs(rootDir, "RequireComplete", requireComplete);

if isempty(checkpointDirs)
    error("No complete checkpoint directories found under: %s", rootDir);
end

entries = struct( ...
    "timeMs", {}, ...
    "snapshotFile", {}, ...
    "compartments", {}, ...
    "values", {}, ...
    "columnNames", {} ...
);

allComps = [];

for k = 1:numel(checkpointDirs)
    ckptDir = checkpointDirs(k);

    snapshotFiles = dir(fullfile(ckptDir, "snapshot_t*.csv"));

    if isempty(snapshotFiles)
        warning("No snapshot_t*.csv found in %s. Skipping.", ckptDir);
        continue;
    end

    if numel(snapshotFiles) > 1
        warning("Multiple snapshot_t*.csv files found in %s. Using the first one.", ckptDir);
    end

    snapshotPath = string(fullfile(snapshotFiles(1).folder, snapshotFiles(1).name));
    T = readCheckpointSnapshotTable(snapshotPath);

    if height(T) ~= 1
        warning("Snapshot file %s has %d rows. Using the first row.", snapshotPath, height(T));
    end

    % Determine time.
    tMs = NaN;

    if timeSource == "json"
        manifest = readCheckpointManifest(ckptDir);

        if ~isempty(manifest) && isfield(manifest, "t_ms_actual")
            tMs = double(manifest.t_ms_actual);
        end
    end

    if isnan(tMs)
        if any(string(T.Properties.VariableNames) == "t_ms")
            tMs = double(T.("t_ms")(1));
        else
            % Fallback: try parsing time from filename.
            tok = regexp(snapshotFiles(1).name, "snapshot_t(\d+)ms\.csv", "tokens", "once");
            if ~isempty(tok)
                tMs = str2double(tok{1});
            else
                tMs = k;
            end
        end
    end

    names = string(T.Properties.VariableNames);

    comps = [];
    vals = [];
    selectedNames = strings(0, 1);

    for c = 1:numel(names)
        info = parseCheckpointColumnName(names(c));

        if ~info.isValid
            continue;
        end

        % Fiber match.
        if fiberMatch == "exact"
            okFiber = info.fiber == fiberName;
        elseif fiberMatch == "contains"
            okFiber = contains(info.fiber, fiberName);
        else
            error("Unknown FiberMatch: %s", fiberMatch);
        end

        % Variable match.
        if variableMatch == "exact"
            okVar = info.variable == variableName;
        elseif variableMatch == "contains"
            okVar = contains(info.variable, variableName);
        else
            error("Unknown VariableMatch: %s", variableMatch);
        end

        if ~(okFiber && okVar)
            continue;
        end

        comps(end+1, 1) = info.compartment; %#ok<AGROW>
        vals(end+1, 1) = double(T.(names(c))(1)); %#ok<AGROW>
        selectedNames(end+1, 1) = names(c); %#ok<AGROW>
    end

    if isempty(comps)
        warning("No matching columns in %s for fiber=%s variable=%s", ...
            snapshotPath, fiberName, variableName);
        continue;
    end

    entries(end+1).timeMs = tMs; %#ok<AGROW>
    entries(end).snapshotFile = snapshotPath;
    entries(end).compartments = comps;
    entries(end).values = vals;
    entries(end).columnNames = selectedNames;

    allComps = union(allComps, comps);
end

if isempty(entries)
    error("No matching checkpoint data found for fiber=%s variable=%s.", fiberName, variableName);
end

if ~isempty(requestedComps)
    allComps = requestedComps(:);
else
    allComps = sort(allComps(:));
end

times = [entries.timeMs](:);

% Sort by time.
[times, order] = sort(times);
entries = entries(order);

Z = nan(numel(entries), numel(allComps));
columnNames = strings(1, numel(allComps));
snapshotFiles = strings(numel(entries), 1);
usedCheckpointDirs = strings(numel(entries), 1);

for i = 1:numel(entries)
    snapshotFiles(i) = entries(i).snapshotFile;

    % Parent checkpoint folder.
    usedCheckpointDirs(i) = string(fileparts(entries(i).snapshotFile));

    for j = 1:numel(entries(i).compartments)
        comp = entries(i).compartments(j);
        colIdx = find(allComps == comp, 1, "first");

        if ~isempty(colIdx)
            Z(i, colIdx) = entries(i).values(j);
            columnNames(colIdx) = entries(i).columnNames(j);
        end
    end
end

S = struct();
S.timesMs = times;
S.compartments = allComps(:).';
S.values = Z;
S.fiberName = fiberName;
S.variableName = variableName;
S.columnNames = columnNames;
S.checkpointDirs = usedCheckpointDirs;
S.snapshotFiles = snapshotFiles;
S.rootDir = rootDir;

end
