% Our model outputs data in chunks
% Each logger defines a selection of variables and compartments that it
% writes to the disk, and policies that determine when data should be saved
% Each logger makes a new directory based on its name, and writes a new H5
% file for each second of simulation time. For example, here's what the
% output directory might look like
%   - Bellinger-ADS/output/Vm/00.h5
%   - Bellinger-ADS/output/Vm/01.h5
%   - Bellinger-ADS/output/All/00.h5
%   - Bellinger-ADS/output/All/01.h5
% Matlab's figures are not very memory efficient and store a copy of all of
% the data being displayed. Therefore, we shouldn't try to be memory
% efficient either. So, we'll concatenate all of the data into a single
% array and return it to the caller
function [var] = LoadOurVar(name, root, logger)

    loggerDir = fullfile(root, 'output', logger);
    files = dir(fullfile(loggerDir, '*.h5'));
    
    file_names = {files.name};
    file_numbers = str2double(regexp(file_names, '\d+', 'match', 'once'));
    [~,sort_idx] = sort(file_numbers);
    files = files(sort_idx);

    var = [];
    
    for i = 1:numel(files)
        f = files(i);
        data = h5read(fullfile(f.folder, f.name), name)';
        if (name == "/t") || (name == "/Iinj")
            data = data';
        end
        var = vertcat(var, data);
    end

end