function prepare_cumulative_ion_flux_plots_for_fiber_and_sim(info, constants, fiber, sim)

title_str = upper(fiber)+"-Fiber Cumulative Potassium Ion Influx to Center Compartment During "+upper(sim)+" Simulation";

incl_idx = find(info.simulation == sim & info.fiberType == fiber);
t = cell(length(incl_idx), 1);
titles = zeros(3,1);
Im_delNk = cell(length(incl_idx), 1);
Ii_delNk = cell(length(incl_idx), 1);
Ji_delNk = cell(length(incl_idx), 1);
Ki_delNk = cell(length(incl_idx), 1);

for i = 1:length(incl_idx)
    if i == 1
        idx = find(info.dynamics(incl_idx) == "original");
    elseif i == 2
        idx = find(info.dynamics(incl_idx) == "modified");
    else
        idx = find(info.dynamics(incl_idx) == "integrated");
    end
    idx = incl_idx(idx);
    titles(i) = info.dynamics_title(idx);
    mid3id = cell2mat(info.mid3id(idx));
    mid3idx = mid3id+1;
    filename = info.dynamics(idx)+"_"+info.fiberType(idx)+"_"+info.simulation(idx)+"_mid_vars.mat";
    if info.environment(idx) == "nrn"

        if exist(filename, "file")
            load(filename, "tmp_t", "vi", "ik", "ki", "kfrac")
        else
            checkpoints_dir = info.root(idx)+info.name(idx)+"\checkpoints";
            tmp_data = load_nrn_timeseries_arrays(checkpoints_dir, ["v", "vext0", "ik", "ki", "nai"]);

            rec3idx = zeros(1,3);
            for j = 1:3
                rec3idx(j) = find(tmp_data.v.comp_ids == mid3id(j));

                if isempty(rec3idx(j))
                    error("Middle compartment or neighbor(s) not recorded.")
                end
            end

            tmp_t = tmp_data.v.time_ms / 1000; % s (NOT ms)
            vi = tmp_data.vext0.data(:,  rec3idx)+tmp_data.v.data(:,  rec3idx); % mV
            ik = tmp_data.ik.data(:,  rec3idx(2)); % mA /cm^2
            ki = tmp_data.ki.data(:,  rec3idx); % mM
            nai = tmp_data.nai.data(:,  rec3idx); % mM

            ci = ki+nai; % mM
            kfrac = ki ./ ci; % unitless
            
            clearvars tmp_data nai ci imK

            save(filename, "tmp_t", "vi", "ik", "ki", "kfrac")
        end
        %% CALCULATE ImK

        Am = cell2mat(info.Am(idx)); % um^2
        Am = Am(info.mid_comp_idx(idx));
        ImK = ik .* Am * 1e-2; % mA/cm^2 x um^2 x (1e-4 cm/um)^2 x 1e6 nA/mA -> nA

        %% CALCULATE IiK
        
        left = 1:2;
        right = 2:3;

        dvi = vi(:,left) - vi(:,right); % (k-1) - (k); % mV

        rho = info.rhoi(idx);
        L = cell2mat(info.w(idx));
        L = L(mid3idx);
        Ai = cell2mat(info.Ai(idx));
        Ai = Ai(mid3idx);                          

        RiK = rho .* ((L(left)/2 ./ Ai(left)).*kfrac(:,left) ...
            + (L(right)/2 ./ Ai(right)).*kfrac(:,right)) * 1e4;
                                            % R = p x (L/A)
                                            % Rtot is half compartments in series.
                                            % (Ohm x cm x um)/(um^2) x 1e4 um/cm -> Ohm

        IiK = dvi ./ RiK * 1e6; % mV / Ohm = mA; mA * 1e6 nA/mA -> nA

        %% CALCULATE JiK

        if info.dynamics(idx) == "modified"
            dki = ki(:,left) - ki(:,right);

            GDK = info.DK(idx) ./ ((L(left)/2 ./ Ai(left)) + (L(right)/2 ./ Ai(right))); % um/ms / um/um^3 -> um^3/ms

            Ndot = -GDK .* dki; % um^3/ms x 1e3 ms/s x 1e-3 mmol/cm^3 x (1e-4 cm / um)^3 x 1e12 fmol/mmol -> fmol/s

            Ndot(:,1) = -Ndot(:,1);

            Ji_delNk{i} = cumtrapz(tmp_t, Ndot);

        end



    else

        if exist(filename, "file")
            load(filename, "tmp_t", "ImK", "IiK", "ki")
        else

            data_dir = info.root(idx)+info.name(idx);
            exp_file = data_dir+"\exp.json";
            exp_info = jsondecode(fileread(fullfile(exp_file)));

            loggers = exp_info.loggers;
            for logger = 1:numel(loggers)
                if string(loggers{logger}.name)=="All"
                    logged_comp_ids = loggers{logger}.compartments;
                    break
                end
            end
            if ~exist("logged_comp_ids","var")
                error("Did not access logger information.")
            end

            rec3idx = zeros(1,3);
            for j = 1:3
                rec3idx(j) = find(logged_comp_ids == mid3id(j));

                if isempty(rec3idx(j))
                    error("Middle compartment or neighbor(s) not recorded.")
                end
            end

            tmp_t = loadCppVar("/t", data_dir, 'All') / 1000; % s

            ImK = loadCppVar("/ImK", data_dir, 'All') * 1e3;
            ImK = ImK(:, rec3idx(2));

            IiK = loadCppVar("/IiK", data_dir, 'All') *1e3;
            IiK = IiK(:, rec3idx(left));

            ki = loadCppVar("/Ki", data_dir, 'All');
            ki = ki(:,rec3idx);

            % save(filename, "tmp_t", "ImK", "IiK", "ki")
        % end
        

    end

    t{i} = tmp_t; % s

    %% MEMBRANE CURRENT DELTA N
    Ndot = ImK /  constants.F * 1e3; % nA / (C/mmol) = 1e-9 C/s x mmol/C x 1e12 fmol/mmol -> fmol/s

    % Positive current from i to p moves ions out of compartment k. 
    %   -> Behavior defines efflux.
    %   -> Negate for influx.
    Ndot = -Ndot;

    Im_delNk{i} = cumtrapz(tmp_t, Ndot);
    

    %% LONGITUDINAL CURRENT DELTA N
    Ndot = IiK /  constants.F  * 1e3; % nA / (C/mmol) = 1e-9 C/s x mmol/C x 1e12 fmol/mmol -> fmol/s

    % Positive current from k-1 to k moves ions into compartment k.
    %   -> Behavior defines influx.
    % Positive current from k to k-1 removes ions from compartment k.
    %   -> Behavior defines efflux.
    %   -> Negate for influx.
    Ndot(:,2) = -Ndot(:,2);

    Ii_delNk{i} = cumtrapz(tmp_t, Ndot); % fmol

    %% CONCENTRATION CHANGE DELTA N
    ki = ki(:,2);
    voli = cell2mat(info.voli(idx));
    voli = voli(mid3idx(2));

    delc = ki - ki(1);

    % Positive change in concentration means ions moving into compartment.
    %   -> Behavior defines influx.

    Ki_delNk{i} = delc * voli * 1e-3; % mM x um^3 x (1e-4 cm/um)^3 x mmol/L/mM x 1e-3 L/mL x mL/cm^3 x 1e12 fmol/mmol -> fmol

end

data.incl_idx = incl_idx;
data.titles = titles;
data.t = t;
data.titles = titles;
data.Im_delNk = Im_delNk;
data.Ii_delNk = Ii_delNk;
data.Ji_delNk = Ji_delNk;
data.Ki_delNk = Ki_delNk;
data.colors = constants.colors;

save("timeseries.mat", "data")


clearvars -except data title_str sim

[T_main, ax] = generate_cumulative_ion_flux_plots(data);

if sim == "ads"
    xlim([0 10])
    ylim([-0.35 0.05])
elseif sim=="dc"
    xlim([0 45])
    ylim([-5 5])
end

title(T_main, title_str)

saveas(gcf, title_str+".png")
saveas(gcf, title_str+".fig")

end


%%

