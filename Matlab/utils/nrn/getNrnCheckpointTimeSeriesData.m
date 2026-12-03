function [data] = getNrnCheckpointTimeSeriesData(nrnDataDir, expType, comps)

expDir = fullfile(nrnDataDir, expType);
dirItems = dir(expDir);
expFolders = {dirItems([dirItems.isdir] & ~ismember({dirItems.name}, {'.', '..'})).name};

if expType == "ADS"
    simName = "repetitivePulse";
    runT_s = 10;
elseif expType == "DC"
    simName = "dc";
    runT_s = 45;
end

fiberTypes = string(fieldnames(comps));

data = struct();
data.t = [];
data.a = struct();
data.a.rec_idxs = [];
data.c = struct();
data.c.rec_idxs = [];

% TODO: Sort expFolders


for i = 1:numel(expFolders)
    expFolder = expFolders{i};
    
    % Load information from the first file

    varFiles = dir(fullfile(expDir, expFolder, simName, "checkpoints", "checkpoint_*", "chunk_*.csv"));
    % Sort by start times to ensure everything is in the right order
    tokens = regexp({varFiles.name}, "chunk_t(\d+)_to_t\d+ms.csv", "tokens", "once");
    starts = str2double([tokens{:}]);
    [~,sorted_idxs] = sort(starts);
    varFiles = varFiles(sorted_idxs);

    if isempty(varFiles)
        continue
    end

    % UGH
    if i == 1
        firstTable = readtable(fullfile(varFiles(i).folder, varFiles(i).name));
        cols = firstTable.Properties.VariableNames;
        for j = 1:length(cols)
            col = cols(j);
            col = col{1};
            match = regexp(col, "^(?<fiber>\w+)_comp(?<comp>\d+)_(?<var>\w+)$", "tokens", "once");
            if isempty(match)
                continue
            end
            fiber = match{1};
            compIdx = str2double(match{2});
            varName = match{3};
    
            if contains(fiber, "tigerholm")
                data.c.(varName) = [];
                data.c.rec_idxs(end+1) = compIdx;
            elseif contains(fiber, "bellinger")
                data.a.(varName) = [];
                data.a.rec_idxs(end+1) = compIdx;
            end
        end
    end

    clear firstTable
    data.a.rec_idxs = sort(unique(data.a.rec_idxs));
    data.c.rec_idxs = sort(unique(data.c.rec_idxs));

    for j = 1:length(varFiles)
        chunk = readtable(fullfile(varFiles(j).folder, varFiles(j).name));
        start_idx = size(data.t, 2) + 1;
        end_idx = size(data.t, 2) + size(chunk, 1);
        data.t(start_idx:end_idx) = chunk.t_ms;

        cols = chunk.Properties.VariableNames;
        for k = 1:length(cols)
            col = cols(k);
            col = col{1};

            match = regexp(col, "^(?<fiber>\w+)_comp(?<comp>\d+)_(?<var>\w+)$", "tokens", "once");
            if isempty(match)
                continue
            end
            fiber = match{1};
            compIdx = str2double(match{2});
            varName = match{3};
    
            if contains(fiber, "tigerholm")
                dataColIdx = find(data.c.rec_idxs == compIdx);
                data.c.(varName)(start_idx:end_idx, dataColIdx) = chunk.(col);
            elseif contains(fiber, "bellinger")
                dataColIdx = find(data.a.rec_idxs == compIdx);
                data.a.(varName)(start_idx:end_idx, dataColIdx) = chunk.(col);
            else
                error(fiber)
            end
        end
    end
end

