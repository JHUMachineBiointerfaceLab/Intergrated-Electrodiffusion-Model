function prepare_potential_heatmaps_for_fiber_and_sim(info, fiber, sim)

    title_str = upper(fiber)+"-Fiber Potentials Along Axon During "+upper(sim)+" Simulation";

    incl_idx = find(info.simulation == sim & info.fiberType == fiber);
    t = cell(length(incl_idx), 1);
    titles = zeros(3,1);
    cid = cell(length(incl_idx), 1);
    Ve = cell(length(incl_idx), 1);
    Vp = cell(length(incl_idx), 1);
    Vm = cell(length(incl_idx), 1);
    Vi = cell(length(incl_idx), 1);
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
            tmp_data = load_nrn_snapshot_arrays(checkpoints_dir, ["v", "vext1", "vext0"]);
            t{i} = tmp_data.v.time_ms / 1000;
            cid{i} = info.centered_comp_nums{idx};
            Ve{i} = tmp_data.vext1.data;
            Vp{i} = tmp_data.vext0.data;
            Vm{i} = tmp_data.v.data;
            Vi{i} = tmp_data.v.data+tmp_data.vext0.data;
        else
            data_dir = info.root(idx)+info.name(idx);
            t{i} = loadCppVar("/t", data_dir, 'Conc') / 1000;
            cid{i} = info.centered_comp_nums{idx};
            Ve{i} = loadCppVar("/Ve", data_dir, 'Conc');
            Vp{i} = loadCppVar("/Vp", data_dir, 'Conc');
            Vm{i} = loadCppVar("/V", data_dir, 'Conc');
            Vi{i} = loadCppVar("/Vi", data_dir, 'Conc');
        end

    end

    data.incl_idx = incl_idx;
    data.titles = titles;
    data.t = t;
    data.cid = cid;
    data.Ve = Ve;
    data.Vp = Vp;
    data.Vm = Vm;
    data.Vi = Vi;

    clearvars t cid Ve Vp Vm Vi tmp_data

    [T_main, ~] = generate_potential_heatmaps(data);

    title(T_main, title_str)

    saveas(gcf, title_str+".png")

end