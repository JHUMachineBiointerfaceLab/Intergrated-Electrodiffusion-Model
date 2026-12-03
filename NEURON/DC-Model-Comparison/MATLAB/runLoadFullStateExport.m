clear; clc;

% z = "dc";
z = "repetitivePulse";

exportRoot = "C:\GitHub\FiberModeling\NEURON\DC-Model-Comparison\data\2026-07-01-14-16-25 bellinger tigerholm\" + z + "\fullStateExport";

data = loadNeuronFullStateExport(exportRoot, ...
    "variablesToLoad", "all");

% disp(data.variableCatalog);
% disp(data.variableNameMap);

% invariantProps.a = data.invariantProperties(string(data.invariantProperties.fiber) == "bellinger_aFiber", :);
% invariantProps.a = sortrows(invariantProps.a, "comp_idx", "ascend");
% 
% invariantProps.c = data.invariantProperties(string(data.invariantProperties.fiber) == "tigerholm_cFiber", :);
% invariantProps.c = sortrows(invariantProps.c, "comp_idx", "ascend");
% 
% save("neuron_invariantProps.mat", "invariantProps");

tMs = data.variables.v.tMs;
tS = tMs / 1000;

%% Fiber Masks

fields = fieldnames(data.variables);
for i = 1:numel(fields)
    compInfo = data.variables.(fields{i}).compartmentInfo;
    fiberMaskA = string(compInfo.fiber) == "bellinger_aFiber";
    

    sortedValues = sortrows([data.variables.(fields{i}).compartmentInfo.comp_idx(fiberMaskA, :) data.variables.(fields{i}).values(:,fiberMaskA)'], 1, "ascend");

    vars.a.(fields{i}) = sortedValues(:, 2:end);

    fiberMaskC = string(compInfo.fiber) == "tigerholm_cFiber";

    sortedValues = sortrows([data.variables.(fields{i}).compartmentInfo.comp_idx(fiberMaskC, :) data.variables.(fields{i}).values(:,fiberMaskC)'], 1, "ascend");

    vars.c.(fields{i}) = sortedValues(:, 2:end);
end

save("neuron_pulsevars.mat", "vars")
%%
compUid = data.variables.v.compUid;
compInfo = data.variables.v.compartmentInfo;
fiberMaskA = string(compInfo.fiber) == "bellinger_aFiber";
fiberMaskC = string(compInfo.fiber) == "tigerholm_cFiber";
compA = compInfo.comp_idx(fiberMaskA);
compC = compInfo.comp_idx(fiberMaskC);

VmA = data.variables.v.values(:, fiberMaskA);
KoA = data.variables.ko.values(:, fiberMaskA);
Vext_eA = data.variables.vext_extracellular_0.values(:, fiberMaskA);

VmC = data.variables.v.values(:, fiberMaskC);
KoC = data.variables.ko.values(:, fiberMaskC);
KiC = data.variables.ki.values(:, fiberMaskC);
NaiC = data.variables.nai.values(:, fiberMaskC);
NaoC = data.variables.nao.values(:, fiberMaskC);
Vext_eC = data.variables.vext_extracellular_0.values(:, fiberMaskC);

comp = [0 0 0 1 1 1 1 1 1];
vars = {VmA, Vext_eA, KoA, VmC, Vext_eC, KoC, KiC, NaoC, NaiC};
varname = ["Vm", "Vext_e", "Ko", "Vm", "Vext_e", "Ko", "Ki", "Nao", "Nai"];
varunit = ["mV", "mV", "mM", "mV", "mV", "mM", "mM", "mM", "mM"];

% xA = compInfo.xc_um(fiberMask);

%% Example: surface plot using compartment index

for i = 1:numel(vars)
    figure;
    if comp(i)
        x = compC;
        n = "C-Fiber";
    else
        x = compA;
        n = "A-Fiber";
    end
    surf(x, tS, vars{i}, vars{i}, "EdgeColor", "none");
    set(gca, "YDir", "reverse");
    xlabel("Compartment Index");
    ylabel("Time (s)");
    zlabel(varname(i) + " (" + varunit(i) + ")");
    title(varname(i));
    colorbar;
    view(2);
end

% %% Example: surface plot using x-position
% figure;
% surf(xA, tMs, VmA, VmA, "EdgeColor", "none");
% set(gca, "YDir", "reverse");
% xlabel("x position (\mum)");
% ylabel("Time (ms)");
% zlabel("Vm (mV)");
% title("Bellinger A-fiber Vm by position");
% colorbar;
% view(2);