function snapshot_data = load_nrn_snapshot_arrays(checkpoints_dir, variable_names)
%LOAD_NRN_SNAPSHOT_ARRAYS Load checkpoint snapshots into numeric structs.
%
% snapshot_data = get_nrn_snapshot_data(checkpoints_dir)
% snapshot_data = get_nrn_snapshot_data(checkpoints_dir, variable_names)
%
% For each variable:
%   snapshot_data.v.checkpoint_number   numeric column vector
%   snapshot_data.v.time_ms             numeric column vector
%   snapshot_data.v.comp_ids            numeric row vector
%   snapshot_data.v.data                numeric matrix
%
% size(snapshot_data.v.data) is:
%   [length(snapshot_data.v.time_ms), length(snapshot_data.v.comp_ids)]

if nargin < 2
    variable_names = [];
end

requested = normalize_variable_names(variable_names);
load_all = isempty(requested);

[folders, checkpoint_numbers] = find_complete_checkpoint_folders(...
    checkpoints_dir ...
    );

snapshot_data = struct();
loaded = strings(0, 1);

for checkpoint_idx = 1:numel(folders)
    snapshot_dir = fullfile(...
        folders(checkpoint_idx).folder, ...
        folders(checkpoint_idx).name, ...
        "snapshot" ...
        );

    if ~isfolder(snapshot_dir)
        continue
    end

    files = dir(fullfile(snapshot_dir, "*.csv"));

    for file_idx = 1:numel(files)
        variable_name = erase(string(files(file_idx).name), ".csv");

        if ~load_all && ~ismember(variable_name, requested)
            continue
        end

        file_path = fullfile(files(file_idx).folder, files(file_idx).name);
        T = readtable(file_path, "VariableNamingRule", "preserve");

        if isempty(T)
            continue
        end

        [time_ms, comp_ids, values] = extract_numeric_data(T, file_path);
        field_name = matlab.lang.makeValidName(variable_name);

        if ~isfield(snapshot_data, field_name)
            snapshot_data.(field_name) = struct(...
                "checkpoint_number", zeros(0, 1), ...
                "time_ms", zeros(0, 1), ...
                "comp_ids", comp_ids, ...
                "data", zeros(0, numel(comp_ids)) ...
                );
        else
            assert_matching_comp_ids(...
                snapshot_data.(field_name).comp_ids, ...
                comp_ids, ...
                file_path ...
                );
        end

        n_rows = numel(time_ms);

        snapshot_data.(field_name).checkpoint_number = [
            snapshot_data.(field_name).checkpoint_number;
            repmat(checkpoint_numbers(checkpoint_idx), n_rows, 1)
            ];

        snapshot_data.(field_name).time_ms = [
            snapshot_data.(field_name).time_ms;
            time_ms
            ];

        snapshot_data.(field_name).data = [
            snapshot_data.(field_name).data;
            values
            ];

        loaded(end + 1, 1) = variable_name; %#ok<AGROW>
    end
end

fields = fieldnames(snapshot_data);

for field_idx = 1:numel(fields)
    field_name = fields{field_idx};
    variable_data = snapshot_data.(field_name);

    sort_matrix = [
        variable_data.checkpoint_number, ...
        variable_data.time_ms
        ];

    [~, order] = sortrows(sort_matrix, [1, 2]);

    variable_data.checkpoint_number = ...
        variable_data.checkpoint_number(order);
    variable_data.time_ms = variable_data.time_ms(order);
    variable_data.data = variable_data.data(order, :);

    key = [
        variable_data.checkpoint_number, ...
        variable_data.time_ms
        ];

    [~, unique_idx] = unique(key, "rows", "stable");

    variable_data.checkpoint_number = ...
        variable_data.checkpoint_number(unique_idx);
    variable_data.time_ms = variable_data.time_ms(unique_idx);
    variable_data.data = variable_data.data(unique_idx, :);

    snapshot_data.(field_name) = variable_data;
end

check_missing_variables(requested, loaded, load_all, "snapshot");
end


function [time_ms, comp_ids, values] = extract_numeric_data(T, file_path)
names = string(T.Properties.VariableNames);

if ~ismember("time_ms", names)
    error("File has no time_ms column: %s", file_path);
end

comp_mask = startsWith(names, "comp_");
comp_names = names(comp_mask);

if isempty(comp_names)
    error("No comp_<id> columns found in: %s", file_path);
end

tokens = regexp(comp_names, '^comp_(\d+)$', 'tokens', 'once');

if any(cellfun(@isempty, tokens))
    error("Invalid compartment column name in: %s", file_path);
end

comp_ids = cellfun(@(x) str2double(x{1}), tokens);
[comp_ids, order] = sort(comp_ids);
comp_names = comp_names(order);

time_ms = double(T{:, "time_ms"});
time_ms = time_ms(:);

values = double(T{:, cellstr(comp_names)});

if size(values, 1) ~= numel(time_ms)
    error("Time/data row mismatch in: %s", file_path);
end

comp_ids = double(comp_ids(:).');
end


function names = normalize_variable_names(names)
if isempty(names)
    names = strings(0, 1);
    return
end

names = string(names);
names = strip(names(:));
names(names == "") = [];
names = erase(names, ".csv");
names = unique(names, "stable");
end


function [folders, checkpoint_numbers] = ...
    find_complete_checkpoint_folders(checkpoints_dir)

checkpoints_dir = char(string(checkpoints_dir));
folders = dir(fullfile(checkpoints_dir, "checkpoint_*"));
folders = folders([folders.isdir]);

checkpoint_numbers = nan(numel(folders), 1);
keep = false(numel(folders), 1);

for idx = 1:numel(folders)
    token = regexp(...
        folders(idx).name, ...
        '^checkpoint_(\d+)$', ...
        'tokens', ...
        'once' ...
        );

    if isempty(token)
        continue
    end

    checkpoint_dir = fullfile(folders(idx).folder, folders(idx).name);

    if ~isfile(fullfile(checkpoint_dir, "COMPLETE"))
        continue
    end

    checkpoint_numbers(idx) = str2double(token{1});
    keep(idx) = true;
end

folders = folders(keep);
checkpoint_numbers = checkpoint_numbers(keep);

[checkpoint_numbers, order] = sort(checkpoint_numbers);
folders = folders(order);

if isempty(folders)
    error("No complete checkpoint folders found in: %s", checkpoints_dir);
end
end


function assert_matching_comp_ids(existing_ids, new_ids, file_path)
if ~isequal(existing_ids, new_ids)
    error("Compartment IDs do not match while loading: %s", file_path);
end
end


function check_missing_variables(requested, loaded, load_all, data_type)
if load_all
    return
end

loaded = unique(loaded, "stable");
missing = setdiff(requested, loaded, "stable");

if ~isempty(missing)
    error(...
        "Requested %s variable(s) not found: %s", ...
        data_type, ...
        strjoin(missing, ", ") ...
        );
end
end
