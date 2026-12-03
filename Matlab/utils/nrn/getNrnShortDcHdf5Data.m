function data = getNrnShortDcHdf5Data(nrnDataDir)

    nrnDataDir = string(nrnDataDir);

    expDir = nrnDataDir+"Short DC\";

    addpath(expDir)
    dirItems = dir(expDir);
    expFolders = {dirItems([dirItems.isdir] & ~ismember({dirItems.name}, {'.', '..'})).name};
    expFolder = string(expFolders{1});

    shortDcDir = expDir+expFolder+"\shortDc\";

    h5Path = fullfile(shortDcDir, "short_dc_full_state.h5");

    if ~isfile(h5Path)
        error("HDF5 file not found: %s", h5Path);
    end

    data = struct();
    data.t = h5read(h5Path, "/time/t_ms");
    data.t = data.t(:);

    fiberRoot = h5info(h5Path, "/fibers");

    for iFiber = 1:numel(fiberRoot.Groups)
        fiberGroup = fiberRoot.Groups(iFiber);
        fiberName = getLastPathToken(fiberGroup.Name);

        if contains(lower(fiberName), "afiber") || contains(lower(fiberName), "bellinger")
            fiberKey = "a";
        elseif contains(lower(fiberName), "cfiber") || contains(lower(fiberName), "tigerholm")
            fiberKey = "c";
        else
            error("Could not identify fiber as A or C from HDF5 group name: %s", fiberName);
        end

        data.(fiberKey) = struct();
        data.(fiberKey).fiber_name = fiberName;
        data.(fiberKey).hdf5_group = fiberGroup.Name;

        signalGroupPath = fiberGroup.Name + "/signals";
        if h5PathExists(h5Path, signalGroupPath)
            data = loadSignals(data, h5Path, fiberKey, signalGroupPath, numel(data.t));
        end

        mechanismGroupPath = fiberGroup.Name + "/mechanisms";
        if h5PathExists(h5Path, mechanismGroupPath)
            data = loadMechanismStates(data, h5Path, fiberKey, mechanismGroupPath, numel(data.t));
        end
    end

    if ~isfield(data, "a")
        warning("No A-fiber group was loaded.");
    end

    if ~isfield(data, "c")
        warning("No C-fiber group was loaded.");
    end
end


function data = loadSignals(data, h5Path, fiberKey, signalGroupPath, nTime)

    info = h5info(h5Path, signalGroupPath);

    for iSignal = 1:numel(info.Groups)
        groupPath = string(info.Groups(iSignal).Name);
        rawName = getLastPathToken(groupPath);
        fieldName = signalNameToField(rawName);

        dataPath = groupPath + "/data";
        compPath = groupPath + "/comp_idx";

        if ~h5PathExists(h5Path, dataPath)
            continue;
        end

        values = readTimeByComp(h5Path, dataPath, nTime);
        compId = readCompId(h5Path, compPath);

        data.(fiberKey).(fieldName).value = values;
        data.(fiberKey).(fieldName).comp_id = compId;
        data.(fiberKey).(fieldName).hdf5_data_path = dataPath;
        data.(fiberKey).(fieldName).hdf5_comp_id_path = compPath;
        data.(fiberKey).(fieldName).original_name = rawName;
    end
end


function data = loadMechanismStates(data, h5Path, fiberKey, mechanismGroupPath, nTime)

    mechRoot = h5info(h5Path, mechanismGroupPath);

    if ~isfield(data.(fiberKey), "gates")
        data.(fiberKey).gates = struct();
    end

    for iMech = 1:numel(mechRoot.Groups)
        mechGroupPath = string(mechRoot.Groups(iMech).Name);
        mechName = getLastPathToken(mechGroupPath);
        mechField = matlab.lang.makeValidName(mechName);

        data.(fiberKey).gates.(mechField) = struct();

        mechInfo = h5info(h5Path, mechGroupPath);

        for iState = 1:numel(mechInfo.Groups)
            stateGroupPath = string(mechInfo.Groups(iState).Name);
            stateName = getLastPathToken(stateGroupPath);
            stateField = matlab.lang.makeValidName(stateName);

            dataPath = stateGroupPath + "/data";
            compPath = stateGroupPath + "/comp_idx";

            if ~h5PathExists(h5Path, dataPath)
                continue;
            end

            values = readTimeByComp(h5Path, dataPath, nTime);
            compId = readCompId(h5Path, compPath);

            data.(fiberKey).gates.(mechField).(stateField).value = values;
            data.(fiberKey).gates.(mechField).(stateField).comp_id = compId;
            data.(fiberKey).gates.(mechField).(stateField).hdf5_data_path = dataPath;
            data.(fiberKey).gates.(mechField).(stateField).hdf5_comp_id_path = compPath;
            data.(fiberKey).gates.(mechField).(stateField).mechanism = mechName;
            data.(fiberKey).gates.(mechField).(stateField).state = stateName;
        end
    end
end


function values = readTimeByComp(h5Path, dataPath, nTime)

    values = h5read(h5Path, dataPath);

    if isvector(values)
        values = values(:);
        return;
    end

    if size(values, 1) == nTime
        return;
    end

    if size(values, 2) == nTime
        values = values.';
        return;
    end

    warning( ...
        "Dataset %s has size [%s], but expected one dimension to match nTime = %d.", ...
        dataPath, num2str(size(values)), nTime ...
    );
end


function compId = readCompId(h5Path, compPath)

    if h5PathExists(h5Path, compPath)
        compId = h5read(h5Path, compPath);
        compId = double(compId(:)).';
    else
        compId = [];
    end
end


function fieldName = signalNameToField(rawName)

    s = lower(string(rawName));

    if s == "vm_mv" || s == "v_mv"
        s = "v";
    elseif s == "e_extracellular_mv"
        s = "e_extracellular";
    elseif s == "nai_mm"
        s = "nai";
    elseif s == "nao_mm"
        s = "nao";
    elseif s == "ki_mm"
        s = "ki";
    elseif s == "ko_mm"
        s = "ko";
    elseif s == "vext_0_mv"
        s = "vext0";
    elseif s == "vext_1_mv"
        s = "vext1";
    else
        suffixes = ["_mm", "_mv", "_um", "_na", "_pa"];

        for i = 1:numel(suffixes)
            suffix = suffixes(i);

            if endsWith(s, suffix)
                s = extractBefore(s, strlength(s) - strlength(suffix) + 1);
                break;
            end
        end

        s = replace(s, "_0", "0");
        s = replace(s, "_1", "1");
    end

    fieldName = matlab.lang.makeValidName(char(s));
end


function token = getLastPathToken(pathText)

    pathText = string(pathText);
    parts = split(pathText, "/");
    parts = parts(parts ~= "");
    token = char(parts(end));
end


function tf = h5PathExists(h5Path, pathText)

    try
        h5info(h5Path, pathText);
        tf = true;
    catch
        tf = false;
    end
end