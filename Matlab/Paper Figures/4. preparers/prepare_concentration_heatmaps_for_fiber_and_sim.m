function prepare_concentration_heatmaps_for_fiber_and_sim(info, fiber, sim)

    title_str = upper(fiber)+"-Fiber Concentration Changes Along Axon During "+upper(sim)+" Simulation";

    incl_idx = find(info.simulation == sim & info.fiberType == fiber);
    t = cell(length(incl_idx), 1);
    titles = zeros(3,1);
    cid = cell(length(incl_idx), 1);
    Ki = cell(length(incl_idx), 1);
    Kp = cell(length(incl_idx), 1);
    Nai = cell(length(incl_idx), 1);
    Nap = cell(length(incl_idx), 1);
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
        if info.environment(idx) == "nrn"
            checkpoints_dir = info.root(idx)+info.name(idx)+"\checkpoints";
            tmp_data = load_nrn_snapshot_arrays(checkpoints_dir, ["ki", "ko", "nai", "nao"]);
            t{i} = tmp_data.ki.time_ms / 1000;
            cid{i} = info.centered_comp_nums{idx};
            Ki{i} = tmp_data.ki.data;
            Kp{i} = tmp_data.ko.data;
            Nap{i} = tmp_data.nao.data;
            Nai{i} = tmp_data.nai.data;
        else
            data_dir = info.root(idx)+info.name(idx);
            t{i} = loadCppVar("/t", data_dir, 'Conc') / 1000;
            cid{i} = info.centered_comp_nums{idx};
            Ki{i} = loadCppVar("/Ki", data_dir, 'Conc');
            Kp{i} = loadCppVar("/Kp", data_dir, 'Conc');
            Nai{i} = loadCppVar("/Nai", data_dir, 'Conc');
            Nap{i} = loadCppVar("/Nap", data_dir, 'Conc');
        end

    end

    data.incl_idx = incl_idx;
    data.titles = titles;
    data.t = t;
    data.cid = cid;
    data.Ki = Ki;
    data.Kp = Kp;
    data.Nai = Nai;
    data.Nap = Nap;

    clearvars t cid Ki Kp Nai Nap tmp_data

    [T_main, ~] = generate_concentration_heatmaps(data);

    title(T_main, title_str)

    saveas(gcf, title_str+".png")

end