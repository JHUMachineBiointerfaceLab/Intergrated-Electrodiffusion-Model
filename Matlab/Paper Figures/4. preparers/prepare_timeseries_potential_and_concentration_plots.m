function prepare_cumulative_ion_flux_plots_for_fiber_and_sim(info, constants, fiber, sim)

title_str = upper(fiber)+"-Fiber Cumulative Potassium Ion Influx to Center Compartment During "+upper(sim)+" Simulation";

incl_idx = find(info.simulation == sim & info.fiberType == fiber);
t = cell(length(incl_idx), 1);
titles = zeros(3,1);
Vi = cell(length(incl_idx), 1);
Vp = cell(length(incl_idx), 1);
Ki = cell(length(incl_idx), 1);
Kp = cell(length(incl_idx), 1);
Nai = cell(length(incl_idx), 1);
Nap = cell(length(incl_idx), 1);

if isfile("timeseries.mat")
    load("timeseries.mat")
else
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

        if info.environment(idx) == "nrn"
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
            Vp{i} = tmp_data.vext0.data(:,  rec3idx);
            Vi{i} = tmp_data.vext0.data(:,  rec3idx)+tmp_data.v.data(:,  rec3idx); % mV;

            Ki{i} = tmp_data.ki.data(:,  rec3idx); % mM
            Kp{i} = tmp_data.ko.data(:,  rec3idx); % mM
            Nai{i} = tmp_data.nai.data(:,  rec3idx); % mM
            Nap{i} = tmp_data.nao.data(:,  rec3idx); % mM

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

            Vi{i} = loadCppVar("/Vi", data_dir, 'All');
            Vi{i} = Vi{i}(:, rec3idx);
            Vp{i} = loadCppVar("/Vp", data_dir, 'All');
            Vp{i} = Vp{i}(:, rec3idx);

            Ki{i} = loadCppVar("/Ki", data_dir, 'All');
            Ki{i} = Ki{i}(:, rec3idx);
            Kp{i} = loadCppVar("/Kp", data_dir, 'All');
            Kp{i} = Kp{i}(:, rec3idx);

            Nai{i} = loadCppVar("/Nai", data_dir, 'All');
            Nai{i} = Nai{i}(:, rec3idx);
            Nap{i} = loadCppVar("/Nap", data_dir, 'All');
            Nap{i} = Nap{i}(:, rec3idx);

        end
        t{i} = tmp_t; % s
    end

    data.incl_idx = incl_idx;
    data.titles = titles;
    data.t = t;
    data.Vi = Vi;
    data.Vp = Vp;
    data.Ki = Ki;
    data.Kp = Kp;
    data.Nai = Nai;
    data.Nap = Nap;

    data.colors = constants.colors;

    save("timeseries.mat", "data")
end

clearvars -except data title_str sim

[ax] = generate_timeseries_potential_and_concentration_plots(data);

if sim == "ads"
    xlim([0 10])
    ylim([-0.35 0.05])
elseif sim=="dc"
    xlim([0 45])
    ylim([-5 5])
end

% title(T_main, title_str)

saveas(gcf, title_str+".png")
saveas(gcf, title_str+".fig")

end

