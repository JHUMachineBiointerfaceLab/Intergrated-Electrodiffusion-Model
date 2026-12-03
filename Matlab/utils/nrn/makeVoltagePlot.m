
rhoe = 300;

dcPath = "C:\Users\grace\OneDrive - Johns Hopkins\Machine Biointerface Lab - Axon Computational Model Teams\Data\Comparison Data\Mixed Neuron Models\dc\";
addpath(genpath(dcPath))

filePattern = fullfile(dcPath, '*.csv');
varFiles = dir(filePattern);

figure
hold on

for i = 1:numel(varFiles)
    filename = varFiles(i).name;
    fullFilePath = fullfile(varFiles(i).folder, filename);
    
    if contains(filename, "tigerholm_")
        m = "orig";
        f = "c";
    elseif contains(filename, "tigerholm2_")
        m = "mod";
        f = "c";
    elseif contains(filename, "bellinger_")
        m = "orig";
        f = "a";
    end

    data = readtable(fullFilePath);

    plot(data.x0_um, data.Ve0_mV);

end

hold off



