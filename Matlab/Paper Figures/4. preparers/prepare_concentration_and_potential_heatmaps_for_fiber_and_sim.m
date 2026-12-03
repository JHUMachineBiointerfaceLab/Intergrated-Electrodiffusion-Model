function prepare_concentration_heatmaps_for_fiber_and_sim(info, fiber, sim)

    title_str = upper(fiber)+"-Fiber Concentration Changes Along Axon During "+upper(sim)+" Simulation";

    incl_idx = find(info.simulation == sim & info.fiberType == fiber);
    t = cell(length(incl_idx), 1);
    titles = zeros(3,1);
    cid = cell(length(incl_idx), 1);
    Ve = cell(length(incl_idx), 1);
    Vp = cell(length(incl_idx), 1);
    Vm = cell(length(incl_idx), 1);
    Vi = cell(length(incl_idx), 1);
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
            tmp_data = load_nrn_snapshot_arrays(checkpoints_dir, ["v", "vext1", "vext0", "ki", "ko", "nai", "nao"]);
            t{i} = tmp_data.ki.time_ms / 1000;
            cid{i} = info.centered_comp_nums{idx};
            Ve{i} = tmp_data.vext1.data;
            Vp{i} = tmp_data.vext0.data;
            Vm{i} = tmp_data.v.data;
            Vi{i} = tmp_data.v.data+tmp_data.vext0.data;
            Ki{i} = tmp_data.ki.data;
            Kp{i} = tmp_data.ko.data;
            Nap{i} = tmp_data.nao.data;
            Nai{i} = tmp_data.nai.data;
        else
            data_dir = info.root(idx)+info.name(idx);
            tmp_t = loadCppVar("/t", data_dir, 'Conc') / 1000;
            [~, samp] = min(abs(tmp_t-t{2}'));
            t{i} = tmp_t(samp,:);
            cid{i} = info.centered_comp_nums{idx};
            tmp_Ve = loadCppVar("/Ve", data_dir, 'Conc');
            Ve{i} = tmp_Ve(samp,:);
            tmp_Vp = loadCppVar("/Vp", data_dir, 'Conc');
            Vp{i} = tmp_Vp(samp,:);
            tmp_Vm = loadCppVar("/V", data_dir, 'Conc');
            Vm{i} = tmp_Vm(samp,:);
            tmp_Vi = loadCppVar("/Vi", data_dir, 'Conc');
            Vi{i} = tmp_Vi(samp,:);
            tmp_Ki = loadCppVar("/Ki", data_dir, 'Conc');
            Ki{i} = tmp_Ki(samp,:);
            tmp_Kp = loadCppVar("/Kp", data_dir, 'Conc');
            Kp{i} = tmp_Kp(samp,:);
            tmp_Nai = loadCppVar("/Nai", data_dir, 'Conc');
            Nai{i} = tmp_Nai(samp,:);
            tmp_Nap = loadCppVar("/Nap", data_dir, 'Conc');
            Nap{i} = tmp_Nap(samp,:);
        end

    end

    data.incl_idx = incl_idx;
    data.t = t;
    data.cid = cid;
    data.Ve = Ve;
    data.Vp = Vp;
    data.Vm = Vm;
    data.Vi = Vi;
    data.Ki = Ki;
    data.Kp = Kp;
    data.Nai = Nai;
    data.Nap = Nap;

    save(fiber+"_"+sim+"_"+"data.mat", "data")

    clearvars -except data title_str

    

    % [T_main, ~] = generate_concentration_heatmaps(data);
    % 
    % title(T_main, title_str)
    % 
    % saveas(gcf, title_str+".png")

end