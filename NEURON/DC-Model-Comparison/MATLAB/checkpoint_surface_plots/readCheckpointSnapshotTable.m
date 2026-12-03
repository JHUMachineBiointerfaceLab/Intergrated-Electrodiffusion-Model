function T = readCheckpointSnapshotTable(csvPath)
% readCheckpointSnapshotTable
%
% Reads a snapshot CSV while preserving original column names.

csvPath = string(csvPath);

try
    T = readtable(csvPath, "VariableNamingRule", "preserve");
catch
    % Older MATLAB fallback.
    T = readtable(csvPath, "PreserveVariableNames", true);
end

end
