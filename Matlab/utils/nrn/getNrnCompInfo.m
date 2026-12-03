function comps = getNrnCompInfo(modelType, nrnDataDir, expType)

nrnDataDir = string(nrnDataDir);
expType = string(expType);

expDir = fullfile(nrnDataDir, expType);

addpath(expDir)
dirItems = dir(expDir);
expFolders = {dirItems([dirItems.isdir] & ~ismember({dirItems.name}, {'.', '..'})).name};
expFolder = string(expFolders{1});

if expType == "ADS"
    simName = "repetitivePulse";
    compDir = fullfile(expDir, expFolder, simName, "fullStateExport");
    compTable = readtable(compDir+"\compartment_id_map.csv");
elseif expType == "DC"
    simName = "dc";
    compDir = fullfile(expDir, expFolder, simName, "fullStateExport");
    compTable = readtable(compDir+"\compartment_id_map.csv");
elseif expType == "Short DC"
    simName = "shortDc";
    compDir = fullfile(expDir, expFolder, simName);
    compTable = readtable(compDir+"\short_dc_compartment_metadata.csv");
end



comps = struct();
fiberTypes = ["a", "c"];

comps.constants.Fara = 96.485; % C/mmol
comps.constants.Rgas = 8.314; % mJ / (K x mmol) = (mV x C) / (K x mmol)
comps.constants.base_Dk = 1.85; % um^2/ms
comps.constants.base_Dna = 1.33; % um^2/ms

comps.a.scalars.Vr = -70; % mV
comps.a.scalars.TC = 36; % deg C
comps.a.scalars.ki0 = 106; % mM
comps.a.scalars.ko0 = 3; % mM
comps.a.scalars.nai0 = 10; % mM
comps.a.scalars.nao0 = 54; % mM
comps.a.scalars.condFactor = 1; % unitless
comps.a.scalars.cm = 2; % uF/cm^2
comps.a.scalars.RTbyF = comps.constants.Rgas*(comps.a.scalars.TC+273) / comps.constants.Fara; % mV


comps.c.scalars.Vr = -55; % mV
comps.c.scalars.TC = 37;  % deg C
comps.c.scalars.ki0 = 121.7; % mM
comps.c.scalars.ko0 = 5.6; % mM
comps.c.scalars.nai0 = 11.4; % mM
comps.c.scalars.nao0 = 154; % mM
comps.c.scalars.condFactor = 2; % unitless
comps.c.scalars.cm = 1; % uF/cm^2
comps.c.scalars.RTbyF = comps.constants.Rgas*(comps.c.scalars.TC+273) / comps.constants.Fara;  % mV
comps.c.scalars.radialD = 1e-4; % 0.1 um/s x 1e-3 s/ms = 1e-4 um/ms

if modelType == "Original Neuron Model"
    comps.a.scalars.rhoi = 70; % Ohm x cm
    comps.a.scalars.rhop = 70; % Ohm x cm
    comps.c.scalars.rhoi = 35.4; % Ohm x cm
    comps.c.scalars.rhop = 1e9; % Ohm x cm
end



for j = 1:numel(fiberTypes)
    c = comps.(fiberTypes(j));

    if modelType == "Original Neuron Model"
        c.scalars.Dk = comps.constants.base_Dk; % um/ms
        c.scalars.Dna = comps.constants.base_Dna; % um/ms

    elseif modelType == "Modified Neuron Model"
        c.scalars.Dk = comps.constants.base_Dk * (c.scalars.TC / 25); % um/ms
        c.scalars.Dna = comps.constants.base_Dna * (c.scalars.TC / 25); % um/ms
    
        Xk = (comps.constants.Rgas*(c.scalars.TC+273))/(c.scalars.condFactor * comps.constants.Fara^2 * c.scalars.Dk * 1e-8 * 1e3); % Ohm x cm x mM
        Xna = (comps.constants.Rgas*(c.scalars.TC+273))/(c.scalars.condFactor * comps.constants.Fara^2 * c.scalars.Dna * 1e-8 * 1e3); % Ohm x cm x mM
    
        rki = Xk / c.scalars.ki0; % Ohm x cm
        rko = Xk / c.scalars.ko0;  % Ohm x cm
        rnai = Xna / c.scalars.nai0;  % Ohm x cm
        rnao = Xna / c.scalars.nao0;  % Ohm x cm
    
        c.scalars.rhoi = (rki * rnai) / (rki + rnai);  % Ohm x cm
        c.scalars.rhop = (rko * rnao) / (rko + rnao);  % Ohm x cm
    end

    fiberMask = find(strcmp(compTable.fiber_type, fiberTypes(j)+"Fiber"));
    c.scalars.Nc = length(fiberMask);
    c.scalars.center_comp_idx = round(c.scalars.Nc / 2);
    fiberCompTable = compTable(fiberMask, :);
    fiberCompTable = sortrows(fiberCompTable, "comp_idx", "ascend");
    c.comp_id = [fiberCompTable.comp_idx(:)];
    c.comp_idx = c.comp_id + 1;
    if strcmp(fiberTypes(j), "a")
        c.secType = string(fiberCompTable.section_type(:));
        c.sec_id = [fiberCompTable.section_type_index(:)];
        c.sec_idx = c.sec_id+1;
        secTypes = ["node", "mas", "ps", "ins"];
        secd = [3.3, 3.3, 6.9, 6.9]; % um
        secs_forLong = [0.002, 0.0025, 0.008, 0.008]; % um
        secs_forRadial = secs_forLong; % um
        secs_forRadial(1) = 1.9; % um

        def_mycm = 0.1; % uF/cm^2
        def_mygm = 0.001; % S/cm^2
        numberOfLamella = 120;

        mygm = def_mygm/(numberOfLamella*2);
        mycm = def_mycm/(numberOfLamella*2);

        secxg = [1e9 mygm mygm mygm]; % S/cm^2
        secxc = [0 mycm mycm mycm]; % uF/cm^2

        d = zeros(c.scalars.Nc,1);
        s_forLong = zeros(c.scalars.Nc,1);
        s_forRadial = zeros(c.scalars.Nc,1);
        xg = zeros(c.scalars.Nc,1);
        xc = zeros(c.scalars.Nc,1);
        for k = 1:numel(secTypes)
            secTypeMask = find(strcmp(fiberCompTable.section_type, secTypes(k)));
            c.sec_comp_idxs.(secTypes(k)) = secTypeMask;
            d(secTypeMask) = secd(k);
            s_forLong(secTypeMask) = secs_forLong(k);
            s_forRadial(secTypeMask) = secs_forRadial(k);
            xg(secTypeMask) = secxg(k);
            xc(secTypeMask) = secxc(k);
        end
        c.d = d;
        c.s_forLong = s_forLong;
        c.s_forRadial = s_forRadial;
        c.xg = xg;
        c.xc = xc;
    else
        c.d = [fiberCompTable.diam_um(:)];
        c.s_forLong = 0.0145 * ones(c.scalars.Nc,1);
        c.s_forRadial = c.s_forLong;
        c.xg = ones(c.scalars.Nc,1)*1e9;
        c.xc = zeros(c.scalars.Nc,1)*c.scalars.cm;
    end 

    c.x0 = [fiberCompTable.x0_um(:)];
    c.x1 = [fiberCompTable.x1_um(:)];
    c.xcen = [fiberCompTable.xc_um(:)];
    c.L = [fiberCompTable.L_um(:)];

    c.Ai = pi * (c.d/2).^2; % um^2
    c.Am = pi * c.d .* c.L; % um^2
    c.Ap = pi * ((c.d/2+c.s_forLong).^2 - (c.d/2).^2); % um^2
    c.Ab = pi * 2 * (c.d/2+c.s_forRadial) .* c.L; % um^2
 
    c.voli = c.Ai .* c.L; % um^2
    c.total_voli = sum(c.voli); % um^2
    c.volp = pi * ((c.d/2+c.s_forRadial).^2 - (c.d/2).^2) .* c.L; % um^2
    c.total_volp = sum(c.volp); % um^2

    c.Ri = c.scalars.rhoi * c.L ./ c.Ai * 1e4; % Ohm
    c.Rp = c.scalars.rhop * c.L ./ c.Ap * 1e4; % Ohm

    comps.(fiberTypes(j)) = c;
end