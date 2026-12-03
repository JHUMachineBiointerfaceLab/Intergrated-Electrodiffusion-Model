function prepare_ads_plots(info)

sim = "ads";

data = struct;

window = struct;
window.width = 500; % ms
window.starts = 0:window.width:(window.width*19);
window.ends = window.starts+window.width;
window.N = numel(window.starts);

data.window = window;



title_str = "ADS Plots";

fibers = ["a", "c"];



for fiber = fibers

    incl_idx = find(info.simulation == sim & info.fiberType == fiber);

    t_cell = cell(length(incl_idx), 1);
    Vm_cell = cell(length(incl_idx), 1);
    % Ki_cell = cell(length(incl_idx), 1);
    % Kp_cell = cell(length(incl_idx), 1);
    % Nai_cell = cell(length(incl_idx), 1);
    % Nap_cell = cell(length(incl_idx), 1);
    dx_cell = cell(length(incl_idx), 1);
    dt_cell = cell(length(incl_idx), 1);
    windows_cell = cell(length(incl_idx), window.N);

    for i = 1:length(incl_idx)
        if i == 1
            idx = find(info.dynamics(incl_idx) == "original");
        elseif i == 2
            idx = find(info.dynamics(incl_idx) == "modified");
        else
            idx = find(info.dynamics(incl_idx) == "integrated");
        end
        idx = incl_idx(idx);
        filename = info.dynamics(idx)+"_"+info.fiberType(idx)+"_"+info.simulation(idx)+"_rec_vars.mat";
        if exist(filename, "file")
            load(filename)
        else
            if info.environment(idx) == "nrn"
                checkpoints_dir = info.root(idx)+info.name(idx)+"\checkpoints";
                tmp_data = load_nrn_timeseries_arrays(checkpoints_dir, ["v", "ko"]);

                select3id = [info.inj_comp_id(idx), info.mid_comp_id(idx), info.rec_comp_id(idx)];

                rec3idx = zeros(1,3);
                for j = 1:3
                    rec3idx(j) = find(tmp_data.v.comp_ids == select3id(j));

                    if isempty(rec3idx(j))
                        error("Selected compartment(s) not recorded.")
                    end
                end

                tmp_t = tmp_data.v.time_ms;
                Vm = tmp_data.v.data(:, rec3idx);
                % Kp = tmp_data.ko.data(:, rec3idx(2));
                % Ki = ones(size(Kp))*info.Ki0(idx);
                % Nai = ones(size(Kp))*info.Nai0(idx);
                % Nap = ones(size(Kp))*info.Nap0(idx);
                x = cell2mat(info.centered_xCs_um(idx));
                x = x(rec3idx);

                % if info.nrnName(idx)~="bellinger"
                %     tmp_data = load_nrn_timeseries_arrays(checkpoints_dir, ["ki", "nai", "nao"]);
                %     Ki = tmp_data.ki.data(:, rec3idx(2));
                %     Nap = tmp_data.nao.data(:, rec3idx(2));
                %     Nai = tmp_data.nai.data(:, rec3idx(2));
                % end
            else
                data_dir = info.root(idx)+info.name(idx);
                exp_file = data_dir+"\exp.json";
                exp_info = jsondecode(fileread(fullfile(exp_file)));

                select3id = [info.inj_comp_id(idx), info.mid_comp_id(idx), info.rec_comp_id(idx)];

                loggers = exp_info.loggers;
                for logger = 1:numel(loggers)
                    if string(loggers{logger}.name)=="Vm"
                        logged_comp_ids = loggers{logger}.compartments;
                        break
                    end
                end
                if ~exist("logged_comp_ids","var")
                    error("Did not access logger information.")
                end

                rec3idx = zeros(1,3);
                for j = 1:3
                    rec3idx(j) = find(logged_comp_ids == select3id(j));

                    if isempty(rec3idx(j))
                        error("Selected compartment(s) not recorded.")
                    end
                end

                tmp_t = loadCppVar("/t", data_dir, 'Vm'); % ms
                tmp_t = tmp_t-98; % , shift to align with 2 ms pulse onset of nrn data


                Vm = loadCppVar("/V", data_dir, 'Vm');
                Vm = Vm(:, rec3idx);

                % Ki = loadCppVar("/Ki", data_dir, 'All');
                % Ki = Ki(:, rec3idx(2));
                % 
                % Kp = loadCppVar("/Kp", data_dir, 'All');
                % Kp = Kp(:, rec3idx(2));
                % 
                % Nai = loadCppVar("/Nai", data_dir, 'All');
                % Nai = Nai(:, rec3idx(2));
                % 
                % Nap = loadCppVar("/Nap", data_dir, 'All');
                % Nap = Nap(:, rec3idx(2));

                x = cell2mat(info.centered_xCs_um(idx));
                x = x(rec3idx);

            end
            % save(filename, "tmp_t", "Vm", "Ki", "Kp", "Nai", "Nap", "x")
            save(filename, "tmp_t", "Vm", "x")
        end

        A_idx = 1;
        B_idx = 3;
        dx_cell{i} = (x(B_idx) - x(A_idx));

        pk_t_A = zeros(1, window.N);
        pk_t_B = zeros(1, window.N);
        dt = zeros(1, window.N);

        for w = 1:window.N

            window_idx = find(tmp_t >= window.starts(w) & tmp_t < window.ends(w));
            window_t = tmp_t(window_idx);
            window_t = window_t - window.starts(w);
            Vm_A = Vm(window_idx, A_idx);
            Vm_B = Vm(window_idx, B_idx);

            % plot(ax,window_t, Vm_A, 'Color',c)
            % plot(ax,window_t, Vm_B, 'Color',c)

            pk_idx_A = find(Vm_A == max(Vm_A),1);
            pk_t_A(w) = window_t(pk_idx_A);

            pk_idx_B = find(Vm_B == max(Vm_B),1);
            pk_t_B(w) = window_t(pk_idx_B);

            % xline(ax, pk_t_A, 'Color',c)
            % xline(ax, pk_t_B, 'Color',c)

            dt(w) = (pk_t_B(w)-pk_t_A(w));

            windows_cell{i,w} = [window_t, Vm_A, Vm_B];
        end

        t_cell{i} = tmp_t;
        Vm_cell{i} = Vm;
        % Ki_cell{i} = Ki;
        % Kp_cell{i} = Kp;
        % Nai_cell{i} = Nai;
        % Nap_cell{i} = Nap;
        dx_cell{i} = x;
        dt_cell{i} = dt;
        pk_t_cell{i, 1} = pk_t_A;
        pk_t_cell{i, 2} = pk_t_B;

        % if info.environment{idx} == "cpp"
        %     figure
        %     plot(tmp_t, Vm, 'k')
        % end

    end

    data.(fiber).t = t_cell;
    data.(fiber).Vm = Vm_cell;
    % data.(fiber).Ki = Ki_cell;
    % data.(fiber).Kp = Kp_cell;
    % data.(fiber).Nai = Nai_cell;
    % data.(fiber).Nap = Nap_cell;
    data.(fiber).dx = dx_cell;
    data.(fiber).dt = dt_cell;
    data.(fiber).pk_t = pk_t_cell;
    data.(fiber).windows = windows_cell;


end

save("ads_data.mat", "data", "info")

% generate_ads_plots(data)


end


% function [CVs, fig] = get_CVs_and_plot_for_check(t, Vm, dx, window)
%
% N = numel(window.starts);
% colors = lines(N);
%
% CVs = zeros(1, N);
%
% fig = figure;
% ax = axes;
% ax.NextPlot = 'add';
%
% plot(ax, t, Vm, 'k')
%
%
% end
