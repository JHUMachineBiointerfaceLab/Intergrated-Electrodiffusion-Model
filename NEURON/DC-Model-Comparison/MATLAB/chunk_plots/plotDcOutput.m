function dc = plotDcOutput(expDir, saveFig, plotOtherVariables, requireCompleteCheckpoints)
% plotDcOutput
%
% Loads and plots checkpointed DC output from the Python/NEURON pipeline.
%
% Expected newer sparse/dense layout:
%   expDir/dc/checkpoints/checkpoint_*/chunk_dense_t*.csv
%   expDir/dc/checkpoints/checkpoint_*/chunk_sparse_t*.csv
%
% Also supports older layout:
%   expDir/dc/checkpoints/checkpoint_*/chunk_t*.csv
%
% Example:
%   expDir = "C:\GitHub\FiberModeling\NEURON\DC-Model-Comparison\data\2026-07-01-12-30-57 bellinger tigerholm";
%   dc = plotDcOutput(expDir, true);
%
% Optional:
%   dc = plotDcOutput(expDir, true, false);
%   dc = plotDcOutput(expDir, true, false, false); % include incomplete checkpoints

    if nargin < 1 || isempty(expDir)
        expDir = uigetdir(pwd, "Select experiment folder");
        if isequal(expDir, 0)
            error("No experiment folder selected.");
        end
    end

    if nargin < 2 || isempty(saveFig)
        saveFig = false;
    end

    if nargin < 3 || isempty(plotOtherVariables)
        plotOtherVariables = true;
    end

    if nargin < 4 || isempty(requireCompleteCheckpoints)
        requireCompleteCheckpoints = true;
    end

    dc = plotCheckpointSimulationOutput( ...
        expDir, ...
        "dc", ...
        saveFig, ...
        plotOtherVariables, ...
        requireCompleteCheckpoints);

end
