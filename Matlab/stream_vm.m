clc;
close all;
clear all;

%%

projectDir = extractBefore(pwd, 'Matlab');
data_path = fullfile(projectDir, "experiments");

exp_name = "Bellinger-ADS";
logger = "Vm";

h5_base = fullfile(data_path, exp_name, "output", logger);

%%

fnum = 0;
fname = fullfile(h5_base, "00.h5");
fid = H5F.open(fname, 'H5F_ACC_RDONLY|H5F_ACC_SWMR_READ', 'H5P_DEFAULT');
tid = H5D.open(fid, "/t");
vid = H5D.open(fid, "/V");

%%

len_last = 0;
t = [];
V = [];

f = figure();
ax = axes();
hLines = [];

function data = readRows(dset_id, row_start, row_count)
    spaceID = H5D.get_space(dset_id);
    ndims = H5S.get_simple_extent_ndims(spaceID);

    if ndims == 1
        start = row_start;
        cnt = row_count;
    else
        [~,dims,~] = H5S.get_simple_extent_dims(spaceID);
        start = [row_start, 0];
        cnt = [row_count, dims(2)];
    end

    H5S.select_hyperslab(spaceID, 'H5S_SELECT_SET', start, [], cnt, []);
    memspaceID = H5S.create_simple(numel(cnt), cnt, []);

    raw = H5D.read(dset_id, 'H5ML_DEFAULT', memspaceID, spaceID, 'H5P_DEFAULT');
    H5S.close(memspaceID); H5S.close(spaceID);

    if ndims == 1
        data = raw(:);
    else
        data = raw;
    end
end



while ishandle(f)
    H5D.refresh(tid);
    H5D.refresh(vid);

    spaceID = H5D.get_space(tid);
    [~,dims,~] = H5S.get_simple_extent_dims(spaceID);
    H5S.close(spaceID);

    len_cur = dims(1);
    len_new = len_cur - len_last;

    if len_new > 0
        t_new = readRows(tid, len_last, len_new);
        v_new = readRows(vid, len_last, len_new);

        t = [t; t_new];
        % V = [V; v_new];
        V = horzcat(V, v_new);
        len_last = len_cur;


        if isempty(hLines)
            nC = size(V, 1);
            hold(ax, 'on');
            hLines = gobjects(nC,1);
            for k = 1:nC
                hLines(k) = plot(ax, t, V(k,:));
            end
            xlabel(ax, 'Simulation Time (ms)')
            ylabel(ax, 'Voltage (mV)')
        else
            for k = 1:nC
                set(hLines(k), 'XData', t, 'YData', V(k,:));
            end
        end
        drawnow limitrate;

    else
        next_fname = fullfile(h5_base, sprintf("%02d.h5", fnum+1));
        if isfile(next_fname)
            fnum = fnum + 1;
            H5D.close(tid);
            H5D.close(vid);
            H5F.close(fid);

            fname = next_fname;
            fid = H5F.open(fname, 'H5F_ACC_RDONLY|H5F_ACC_SWMR_READ', 'H5P_DEFAULT');
            tid = H5D.open(fid, "/t");
            vid = H5D.open(fid, "/V");

            len_last = 0;
        end
    end

    pause(0.05);

end

H5D.close(tid);
H5D.close(vid);
H5F.close(fid);
