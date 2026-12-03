function data = getNrnCheckpointStateData(nrnDataDir, expType, comps)

nrnDataDir = string(nrnDataDir);
expType = string(expType);

expDir = fullfile(nrnDataDir, expType);

addpath(expDir)
dirItems = dir(expDir);
expFolders = {dirItems([dirItems.isdir] & ~ismember({dirItems.name}, {'.', '..'})).name};

if expType == "ADS"
    simName = "repetitivePulse";
    runT_s = 10;
elseif expType == "DC"
    simName = "dc";
    runT_s = 45;
end

fiberTypes = ["a","c"];

data = struct();
data.t = [];

for i = 1:numel(expFolders)
    expFolder = string(expFolders{i});
    addtime = 1;
    if i == 1
        % SET UP VARIABLE EXTRACTION
        varDir = fullfile(expDir, expFolder, simName, "fullStateExport\time_variant_by_variable");
        varItems = dir(varDir);
        varFiles = {varItems(~ismember({varItems.name}, {'.', '..'})).name};
        for v = 1:numel(varFiles)
            varNames(v) = extractBefore(string(varFiles{v}), ".csv");
        end
        
        concVars = ["ki", "ko", "ek", "nai", "nao", "ena"];
        potentialVars = ["v", "vext_0", "vext_1", "vext_extracellular_0", "vext_extracellular_1"];
    
        for v = 1:numel(varNames)
            if ismember(varNames(v), concVars)
                for j = 1:numel(fiberTypes)
                    data.(fiberTypes(j)).conc.(varNames(v)) = [];
                end

            elseif ismember(varNames(v), potentialVars)
                for j = 1:numel(fiberTypes)
                    data.(fiberTypes(j)).potential.(varNames(v)) = [];
                end

            elseif contains(varNames(v), "tigerholm")
                data.c.gates.(varNames(v)) = [];

            elseif contains(varNames(v), "bellinger")
                data.a.gates.(varNames(v)) = [];
            end
        end
        start_row = 1;
    else
        start_row = 2;
    end

    % Variable Extraction
    varDir = fullfile(expDir, expFolder, simName, "\fullStateExport\time_variant_by_variable");
    comp_range = [1 2];
    for j = 1:numel(fiberTypes)
        varTypes = string(fieldnames(data.(fiberTypes(j))));
        comp_range(1) = comp_range(2)+1;
        comp_range(2) = comp_range(1)+comps.(fiberTypes(j)).scalars.Nc-1;
        for type = 1:numel(varTypes)
            vars = string(fieldnames(data.(fiberTypes(j)).(varTypes(type))));
            for v = 1:numel(vars)
                try
                    loadedData = readtable(fullfile(varDir, vars(v)+".csv"));
                    if addtime
                        data.t = [data.t; loadedData(start_row:end,1)];
                        addtime = 0;
                    end
                    fiberMaskedData = table2array(loadedData(start_row:end, comp_range(1):comp_range(2)));
                    data.(fiberTypes(j)).(varTypes(type)).(vars(v)) = [data.(fiberTypes(j)).(varTypes(type)).(vars(v)); fiberMaskedData];
                catch
                    disp(vars(v)+".csv not found.")
                end
            end

        end

    end

end





