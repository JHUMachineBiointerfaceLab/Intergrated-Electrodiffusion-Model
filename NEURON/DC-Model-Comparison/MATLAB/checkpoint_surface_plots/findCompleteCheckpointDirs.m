function checkpointDirs = findCompleteCheckpointDirs(rootDir, varargin)
% findCompleteCheckpointDirs
%
% Finds completed checkpoint directories.
%
% Supports either:
%   1. rootDir is the parent folder containing checkpoint_000001, ...
%   2. rootDir itself is a single checkpoint folder containing COMPLETE
%
% Usage:
%   checkpointDirs = findCompleteCheckpointDirs(rootDir)
%   checkpointDirs = findCompleteCheckpointDirs(rootDir, "RequireComplete", true)

p = inputParser;
addRequired(p, "rootDir");
addParameter(p, "RequireComplete", true);
parse(p, rootDir, varargin{:});

rootDir = string(p.Results.rootDir);
requireComplete = logical(p.Results.RequireComplete);

if ~isfolder(rootDir)
    error("Root directory does not exist: %s", rootDir);
end

checkpointDirs = strings(0, 1);

% Case 1: rootDir itself is a checkpoint directory.
hasSnapshotHere = ~isempty(dir(fullfile(rootDir, "snapshot_t*.csv")));
hasCompleteHere = isfile(fullfile(rootDir, "COMPLETE"));

if hasSnapshotHere && (~requireComplete || hasCompleteHere)
    checkpointDirs(end+1, 1) = rootDir;
    return;
end

% Case 2: rootDir contains checkpoint_* folders.
d = dir(fullfile(rootDir, "checkpoint_*"));

for k = 1:numel(d)
    if ~d(k).isdir
        continue;
    end

    ckptDir = string(fullfile(d(k).folder, d(k).name));

    hasSnapshot = ~isempty(dir(fullfile(ckptDir, "snapshot_t*.csv")));
    hasComplete = isfile(fullfile(ckptDir, "COMPLETE"));

    if hasSnapshot && (~requireComplete || hasComplete)
        checkpointDirs(end+1, 1) = ckptDir; %#ok<AGROW>
    end
end

% Sort by checkpoint index if possible.
if ~isempty(checkpointDirs)
    idx = nan(numel(checkpointDirs), 1);

    for k = 1:numel(checkpointDirs)
        [~, name] = fileparts(checkpointDirs(k));
        tok = regexp(name, "checkpoint_(\d+)", "tokens", "once");

        if ~isempty(tok)
            idx(k) = str2double(tok{1});
        else
            idx(k) = k;
        end
    end

    [~, order] = sort(idx);
    checkpointDirs = checkpointDirs(order);
end

end
