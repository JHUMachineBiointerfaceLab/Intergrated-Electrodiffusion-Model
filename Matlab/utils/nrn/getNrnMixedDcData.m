% function [outputArg1,outputArg2] = getNrnMixedDcData(path)


dcPath = "C:\Users\grace\OneDrive - Johns Hopkins\Machine Biointerface Lab - Axon Computational Model Teams\Data\Comparison Data\Mixed Neuron Models\dc\";
addpath(genpath(dcPath))

filePattern = fullfile(dcPath, '*.csv');
varFiles = dir(filePattern);

for i = 1:numel(varFiles)
    filename = varFiles(i).name;
    fullFilePath = fullfile(varFiles(i).folder, filename);
    
    if contains(filename, "tigerholm_")
        m = "orig";
    elseif contains(filename, "tigerholm2_")
        m = "mod";
    elseif contains(filename, "bellinger_")
        continue
    end

    data = readtable(fullFilePath);



end





