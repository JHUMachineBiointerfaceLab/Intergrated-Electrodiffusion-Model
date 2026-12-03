

dataDir = "C:\GitHub\FiberModeling\NEURON\DC-Model-Comparison\data\";

availableExpDirs = dir(dataDir);
availableExpDirs = availableExpDirs([availableExpDirs.isdir]);

names = string({availableExpDirs.name});
isExperiment = names ~= "." & names ~= "..";

availableExpDirs = availableExpDirs(isExperiment);

if isempty(availableExpDirs)
    error("No experiment folders found in: %s", dataDir);
end

[~, order] = sort([availableExpDirs.datenum], "descend");
availableExpDirs = availableExpDirs(order);

selExp = availableExpDirs(1);
expDir = fullfile(dataDir, "2026-07-14-01-44-48 bellinger2 tigerholm2");

fprintf("Selected experiment folder:\n  %s\n", expDir);

% if isfolder(fullfile(expDir, "shortPulse"))
%     shortPulse = plotShortPulseOutput(expDir, true);
% end
% 
% if isfolder(fullfile(expDir, "repetitivePulse"))
%     repPulse = plotRepetitivePulseOutput(expDir, true);
% end

if isfolder(fullfile(expDir, "dc"))
    dc = plotDcOutput(expDir, true);
end
