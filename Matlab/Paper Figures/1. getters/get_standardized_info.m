
function [info, constants] = get_standardized_info(base_dir, selected_nrn_run)

titles = ["Original Neuron Model",...
    "Modified Neuron Model",...
    "Our Integrated Model"];

addpath(genpath(base_dir))

% NEURON PATHS & CONFIG FILES
nrn_base_dir = base_dir+"Mixed Neuron Models\";

nrn_run_dir = nrn_base_dir+selected_nrn_run;
nrn_config_dir = nrn_run_dir + "\config";

nrn_fibers_config = jsondecode(fileread(nrn_config_dir+"\fibers.json"));
nrn_simulations_config = jsondecode(fileread(nrn_config_dir+"\simulations.json"));

% CPP PATHS
cpp_base_dir = base_dir+"Integrated Model\";

% SHARED TABLE
fiberTypes = string(unique({nrn_fibers_config.fiberType}));
dynamics = [sort(string(unique({nrn_fibers_config.dynamics})), "descend"), "integrated"];
sims = string({nrn_simulations_config([nrn_simulations_config.enabled]).name});

headers = ["environment", "dynamics", "dynamics_title", "fiberType", "author", "nrnName", "simulation", "name", "root"];
numCols = numel(headers);
dataTypes = [repmat("string", 1, numCols)];
numRows = numel(sims) * numel(dynamics) * numel(fiberTypes);
info = table('Size', [numRows, numCols], 'VariableTypes', dataTypes, 'VariableNames', headers);
n = 0;
for i = 1:numel(sims)
    for j = 1:numel(fiberTypes)
        if fiberTypes(j)=="a"
            author = "bellinger";
        else 
            author = "tigerholm";
        end
        for k = 1:numel(dynamics)
            if dynamics(k)=="original"
                env = "nrn";
                nrnName = author;
                name = sims(i)+"_"+nrnName;
                root = nrn_run_dir + "\jobs\";
                dyn_title = "Original NEURON Model";
            elseif dynamics(k)=="modified"
                env = "nrn";
                nrnName = author+"2";
                name = sims(i)+"_"+nrnName;
                root = nrn_run_dir + "\jobs\";
                dyn_title = "Modified NEURON Model";
            else
                env = "cpp";
                if author=="bellinger"
                    firstpart = "Bellinger";
                else
                    firstpart = "Tiger";
                end
                if sims(i)=="dc"
                    secondpart = "DC";
                elseif sims(i)=="ads"
                    secondpart = "ADS";
                else
                    secondpart = "";
                end
                name = firstpart+"-"+secondpart;
                root = cpp_base_dir;
                dyn_title = "Integrated Electrodiffusion Model";
            end

            n = n+1;
            info(n, :) = {env, dynamics(k), dyn_title, fiberTypes(j), author, nrnName, sims(i), name, root};
        end
    end
end

%% GEOMETRY/FIBER INFORMATION

constants = struct();
constants.F = 96.485; % C/mmol
constants.Rgas = 8.314; % mJ / (K x mmol) = (mV x C) / (K x mmol)
constants.base_DK = 1.85; % um^2/ms
constants.base_DNa = 1.33; % um^2/ms

constants.colors.e = [97 200 224]/255;
constants.colors.b = [240 219 59]/255;
constants.colors.p = [103 180 83]/255;
constants.colors.m = [233 84 140]/255;
constants.colors.i = [103 89 161]/255;

for i = 1:numRows

    % INFORMATION SHARED BY FIBERTYPE, REGARDLESS OF ENV OR DYNAMICS
    if info.fiberType(i)=="a"
        info.Vr(i) = -70; % mV
        info.TC(i) = 36; % deg C
        info.Ki0(i) = 106; % mM
        info.Kp0(i) = 3; % mM
        info.Nai0(i) = 10; % mM
        info.Nap0(i) = 54; % mM
        info.cm(i) = 2; % uF/cm^2
        info.condFactor(i) = 1; % unitless
        
    elseif info.fiberType(i)=="c"
        info.Vr(i) = -55; % mV
        info.TC(i) = 37; % deg C
        info.Ki0(i) = 121.7; % mM
        info.Kp0(i) = 5.6; % mM
        info.Nai0(i) = 11.4; % mM
        info.Nap0(i) = 154; % mM
        info.cm(i) = 1; % uF/cm^2
        info.condFactor(i) = 2; % unitless
        info.radialD(i) = 1e-4; % 0.1 um/s x 1e-3 s/ms = 1e-4 um/ms

    end

    % INFORMATION SHARED BY ENV
    if info.environment(i)=="nrn"
        % load geometry csv
        geom_csv = nrn_run_dir+"\geometry\"+info.author(i)+"_"+info.fiberType(i)+"_geometry.csv";
        geom_table = readtable(geom_csv);

        % compartment "IDs" (python/cpp 0-start indexing, 0->Nc-1)
        info.comp_ids(i) = {[geom_table.comp_id]};

        % compartment "indices" (matlab 1-start indexing, 1->Nc)
        info.comp_idxs(i) = {cell2mat(info.comp_ids(i))+1};

        % number of compartments
        info.Nc(i) = length(cell2mat(info.comp_ids(i)));

        % compartment section type (i.e. node=NR, mas=PN, ps=JP, ins=IN)
        if info.fiberType(i)=="a"
            info.section_types(i) = {[string(geom_table.section_type)]};
        end

        % compartment "ID" (0-start indexing) of middle/center compartment
        info.mid_comp_id(i)  = floor(info.Nc(i)/2);

        % compartment "ID" (0-start indexing) of middle/center compartment
        % and neighbors on each side
        info.mid3id(i) = {(info.mid_comp_id(i)-1):(info.mid_comp_id(i) +1)};

        % compartment "index" (1-start indexing) of middle/center compartment
        info.mid_comp_idx(i)  = ceil(info.Nc(i)/2);

        % x-position of middle compartment's center with respect to the
        % starting edge of the axon, which was initially defined as x=0
        info.mid_comp_xC_um(i) = geom_table.xc_um(info.mid_comp_idx(i));

        % x-position of each compartment's center with respect to the
        % center of the middle compartment, redefined as x=0
        info.centered_xCs_um(i) = {[geom_table.mid_xc_um]};

        % redefined compartment "number" with respect to middle
        % compartment, which is labeled as compartment # 0
        info.centered_comp_nums(i) = {cell2mat(info.comp_ids(i))-info.mid_comp_id(i)};

        % width of each compartment
        info.w(i) = {[geom_table.x1_um]-[geom_table.x0_um]};

        if info.simulation(i)=="ads"
            exp_file = nrn_run_dir+"\config\fibers.json"; 
            exp_info = jsondecode(fileread(fullfile(exp_file)));

            fiber_idx = find({exp_info.name}==info.nrnName(i));
            info.inj_comp_id(i) = exp_info(fiber_idx).injectedStimOpts.comp_id;
            info.inj_comp_idx(i) = info.inj_comp_id(i)+1;
            centered_xC = cell2mat(info.centered_xCs_um(i));
            info.centered_x_inj(i) = centered_xC(info.inj_comp_idx(i));

            [~,info.rec_comp_idx(i)] = min(abs(centered_xC+info.centered_x_inj(i)));
            info.centered_x_rec(i) = centered_xC(info.rec_comp_idx(i));
            info.rec_comp_id(i) = info.rec_comp_idx(i)-1;
        end

       
        %% INFORMATION SHARED BY ENV BUT DIFFERS BY DYNAMIC AND/OR FIBERTYPE
        if info.dynamics(i)=="original"
            info.DK(i) = constants.base_DK;
            info.DNa(i) = constants.base_DNa;
            
            if info.fiberType(i)=="a"
                info.rhoi(i) = 70;
                info.rhop(i) = 70;
            elseif info.fiberType(i)=="c"
                info.rhoi(i) = 35.4;
                info.rhop(i) = 1e9;
            end

        elseif info.dynamics(i)=="modified"
            info.DK(i) = constants.base_DK * info.TC(i) / 25;
            info.DNa(i) = constants.base_DNa * info.TC(i) / 25;

            XK = (constants.Rgas*(info.TC(i)+273))/(info.condFactor(i) * constants.F^2 * info.DK(i) * 1e-8 * 1e3); % Ohm x cm x mM
            XNa = (constants.Rgas*(info.TC(i)+273))/(info.condFactor(i) * constants.F^2 * info.DNa(i) * 1e-8 * 1e3); % Ohm x cm x mM

            rki = XK / info.Ki0(i); % Ohm x cm
            rko = XK / info.Kp0(i);  % Ohm x cm
            rnai = XNa / info.Nai0(i);  % Ohm x cm
            rnao = XNa / info.Nap0(i);  % Ohm x cm

            info.rhoi(i) = (rki * rnai) / (rki + rnai);  % Ohm x cm
            info.rhop(i) = (rko * rnao) / (rko + rnao);  % Ohm x cm
        end

        


    elseif info.environment(i)=="cpp"
        % load geometry json
        geom_file = cpp_base_dir+"\"+info.name(i)+"\output\axonpat.json";
        geom_info = jsondecode(fileread(fullfile(geom_file)));



        % x-position of each compartment's center with respect to the
        % left edge of the axon, defined as x=0
        xC_um = geom_info.fiber.xC * 1e4;

        % number of compartments
        info.Nc(i) = length(xC_um);

        % compartment "ID" (0-start indexing) of middle/center compartment
        info.comp_ids(i) = {(0:(info.Nc(i)-1))'};

        % compartment "indices" (matlab 1-start indexing, 1->Nc)
        info.comp_idxs(i) = {cell2mat(info.comp_ids(i))+1};

        % compartment section type (i.e. node=NR, mas=PN, ps=JP, ins=IN)
        axonpat = geom_info.fiber.axonpat;
        if info.fiberType(i)=="a"
            section_types = strings(size(axonpat));
            section_types(axonpat == 0) = "ins";
            section_types(axonpat == 1) = "ps";
            section_types(axonpat == 2) = "mas";
            section_types(axonpat == 3) = "node";


            info.section_types(i) = {section_types};
        end

        % compartment "ID" (0-start indexing) of middle/center compartment
        info.mid_comp_id(i)  = floor(info.Nc(i)/2);

        % compartment "index" (1-start indexing) of middle/center compartment
        info.mid_comp_idx(i)  = ceil(info.Nc(i)/2);

        % compartment "ID" (0-start indexing) of middle/center compartment
        % and neighbors on each side
        info.mid3id(i) = {(info.mid_comp_id(i)-1):(info.mid_comp_id(i) +1)};

        % x-position of middle compartment's center with respect to the
        % starting edge of the axon, which was initially defined as x=0
        info.mid_comp_xC_um(i) = xC_um(info.mid_comp_idx(i));

        % x-position of each compartment's center with respect to the
        % center of the middle compartment, redefined as x=0
        info.centered_xCs_um(i) = {xC_um-info.mid_comp_xC_um(i)};

        % redefined compartment "number" with respect to middle
        % compartment, which is labeled as compartment # 0
        info.centered_comp_nums(i) = {cell2mat(info.comp_ids(i))-info.mid_comp_id(i)};

        if info.simulation(i)=="ads"
            exp_file = cpp_base_dir+"\"+info.name(i)+"\exp.json"; 
            exp_info = jsondecode(fileread(fullfile(exp_file)));

            info.centered_x_inj(i) = exp_info.ap_injection.x * 1e4 - info.mid_comp_xC_um(i);
            centered_xC = cell2mat(info.centered_xCs_um(i));
            [~,info.inj_comp_idx(i)] = min(abs(centered_xC-info.centered_x_inj(i)));
            info.inj_comp_id(i) = info.inj_comp_idx(i)-1;
            [~,info.rec_comp_idx(i)] = min(abs(centered_xC+info.centered_x_inj(i)));
            info.centered_x_rec(i) = centered_xC(info.rec_comp_idx(i));
            info.rec_comp_id(i) = info.rec_comp_idx(i)-1;
        end
        
    end

    % INFORMATION THAT DIFFERS BY FIBERTYPE, BUT NOT ENV OR DYNAMICS
    if info.fiberType(i)=="a"
        secTypes = ["node", "mas", "ps", "ins"];
        secd = [3.3, 3.3, 6.9, 6.9]; % um
        secw = [1, 3, 46, 1051/6]; % um
        d = zeros(1,info.Nc(i));
        w = zeros(1,info.Nc(i));
        for k = 1:numel(secTypes)
            secTypeMask = find(cell2mat(info.section_types(i)) == secTypes(k));

            d(secTypeMask) = secd(k);
            w(secTypeMask) = secw(k);
        end
        info.d(i) = {d};
        info.w(i) = {w};
    elseif info.fiberType(i)=="c"
        info.d(i) = {1*ones(1, info.Nc(i))};
        info.w(i) = {50*ones(1, info.Nc(i))};
    end
    info.Ai(i) = {pi * (cell2mat(info.d(i))/2).^2};
    info.voli(i) = {cell2mat(info.Ai(i)) .* cell2mat(info.w(i))};
    info.Am(i) = {pi * cell2mat(info.d(i)) .* cell2mat(info.w(i))};

end
