function out = loadShortDcHdf5(shortDcDir)
% loadShortDcHdf5
%
% Lightweight MATLAB helper for the shortDc HDF5 output.
%
% Example:
%   out = loadShortDcHdf5("C:\path\to\experiment\shortDc");
%   t = out.time_ms;
%   vPath = "/fibers/bellinger2_aFiber/signals/v_mV/data";
%   v = out.read(vPath);
%   compIdx = out.readCompIdx(vPath);
%
% The data datasets are n_time x n_recorded_compartments_for_that_variable.
% Use the matching comp_idx dataset to map columns back to compartment IDs.

    shortDcDir = string(shortDcDir);
    h5Path = fullfile(shortDcDir, "short_dc_full_state.h5");
    catalogPath = fullfile(shortDcDir, "short_dc_signal_catalog.csv");
    metadataPath = fullfile(shortDcDir, "short_dc_compartment_metadata.csv");
    manifestPath = fullfile(shortDcDir, "short_dc_manifest.json");

    if ~isfile(h5Path)
        error("HDF5 file not found: %s", h5Path);
    end

    out = struct();
    out.shortDcDir = shortDcDir;
    out.h5Path = h5Path;
    out.time_ms = h5read(h5Path, "/time/t_ms");

    if isfile(catalogPath)
        out.catalog = readtable(catalogPath, "TextType", "string");
    else
        out.catalog = table();
    end

    if isfile(metadataPath)
        out.compartmentMetadata = readtable(metadataPath, "TextType", "string");
    else
        out.compartmentMetadata = table();
    end

    if isfile(manifestPath)
        out.manifestText = fileread(manifestPath);
    else
        out.manifestText = "";
    end

    out.info = h5info(h5Path);
    out.read = @(datasetPath) h5read(h5Path, char(datasetPath));
    out.readCompIdx = @(datasetPath) readMatchingCompIdx(h5Path, out.catalog, datasetPath);
    out.find = @(fiber, category, variable) findShortDcCatalogRows(out.catalog, fiber, category, variable);
end


function compIdx = readMatchingCompIdx(h5Path, catalog, datasetPath)
    datasetPath = string(datasetPath);

    if isempty(catalog) || height(catalog) == 0
        error("Catalog is empty, so the comp_idx path cannot be looked up.");
    end

    rowIdx = find(string(catalog.hdf5_data_path) == datasetPath, 1, "first");

    if isempty(rowIdx)
        error("Dataset path not found in catalog: %s", datasetPath);
    end

    compIdxPath = catalog.hdf5_comp_idx_path(rowIdx);
    compIdx = h5read(h5Path, char(compIdxPath));
end


function rows = findShortDcCatalogRows(catalog, fiber, category, variable)
    rows = catalog;

    if nargin >= 2 && strlength(string(fiber)) > 0
        rows = rows(string(rows.fiber) == string(fiber), :);
    end

    if nargin >= 3 && strlength(string(category)) > 0
        rows = rows(string(rows.category) == string(category), :);
    end

    if nargin >= 4 && strlength(string(variable)) > 0
        rows = rows(string(rows.variable) == string(variable), :);
    end
end
