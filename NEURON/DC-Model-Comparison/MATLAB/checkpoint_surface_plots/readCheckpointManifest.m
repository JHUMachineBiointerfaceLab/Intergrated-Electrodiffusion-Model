function manifest = readCheckpointManifest(checkpointDir)
% readCheckpointManifest
%
% Reads checkpoint_*.json from one checkpoint directory.
% Returns [] if no JSON file exists.

checkpointDir = string(checkpointDir);

jsonFiles = dir(fullfile(checkpointDir, "checkpoint_*.json"));

if isempty(jsonFiles)
    manifest = [];
    return;
end

if numel(jsonFiles) > 1
    warning("Multiple checkpoint_*.json files found in %s. Using the first one.", checkpointDir);
end

jsonPath = fullfile(jsonFiles(1).folder, jsonFiles(1).name);
txt = fileread(jsonPath);
manifest = jsondecode(txt);

end
