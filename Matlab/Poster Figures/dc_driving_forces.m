% Poster version of paper Figure 4: electrical and chemical driving forces
% during DC block, Modified NEURON model vs. our IEM, for one fiber (the
% C-fiber; set fiber = "a" for the A-fiber). The paper's cumulative K+ flux
% line plots are left out.
%
% Uses the same processed data as the paper figure
% (Final Figure Scripts/data_checkpoint.mat, made by
% load_and_save_figure_data.m). Paths are relative to this script, so it
% runs from any folder. Requires cmocean on the MATLAB path; the PDF needs
% Inkscape (see utils/posterExport.m), otherwise use the SVG.

clc;
close all;
clearvars;

%% Settings

scriptDir  = fileparts(mfilename("fullpath"));
matlabDir  = fileparts(scriptDir);
addpath(fullfile(scriptDir, "utils"));

dataFile   = fullfile(matlabDir, "Final Figure Scripts", "data_checkpoint.mat");
exportDir  = fullfile(matlabDir, "exports");   % created if it doesn't exist
exportName = "fig_dc_driving_forces";

pngDpi  = 900;
pxPerIn = 1200;     % heatmap image pixels per inch of panel
fs      = 11;       % font size (pt)

fiber     = "c";
fiberName = struct("a", "A-Fiber", "c", "C-Fiber");
models    = [2, 3];     % data_checkpoint cells: 1 = original NEURON, 2 = modified NEURON, 3 = IEM
modelName = ["Modified NEURON", "IEM"];

% One row per variable. Rows with the same group share color limits.
% White (the colormap's center) sits at pivot; NaN = the variable's initial
% (resting) value. Color limits are the data range rounded outward to a
% multiple of step, and one unit is the same color change on both sides
% of the pivot.
vars   = ["Ve", "Vp", "Vi", "Vm", "Kp", "Ki"];
labels = ["V_e (mV)", "V_p (mV)", "V_i (mV)", "V_m (mV)", "[K^+]_p (mM)", "[K^+]_i (mM)"];
group  = [1    1    1    2    3    4  ];
pivot  = [0    0    0    NaN  NaN  NaN];
step   = struct( ...                        % per fiber (C-fiber K_i spans ~70 mM, A-fiber ~7)
    "a", [50   50   50   10   1    1  ], ...
    "c", [50   50   50   10   1    10 ]);

tLims     = [0 45];         % s
tTicks    = 0:15:45;
compLims  = struct("a", [-110 110], "c", [-229 229]);   % compartment # rel. to center
nodeTicks = -110:11:110;    % A-fiber nodes of Ranvier (minor ticks)

% Layout (inches). gapAfter(k) is the space below row k (larger between
% groups). The figure size is built from these, so the exported page is
% exactly this size.
L = struct( ...
    "left", 0.8, "top", 0.8, "bottom", 0.7, ...
    "panelW", 2.6, "panelH", 1.0, "gapW", 0.3, ...
    "cbGap", 0.1, "cbW", 0.14, "cbLabel", 0.85);
gapAfter = [0.22 0.22 0.35 0.35 0.22];

%% Load

if ~isfile(dataFile)
    error("Data file not found: %s", dataFile);
end
S = load(dataFile, "data");
d = S.data.dc.(fiber);

%% Color limits per group

nM = numel(models);
nR = numel(vars);

lims  = zeros(nR, 2);
pivs  = zeros(nR, 1);
for g = unique(group)
    rows = find(group == g);
    p = pivot(rows(1));
    if isnan(p)
        p = d.(vars(rows(1))){models(1)}(1,1);
    end
    lo = p;
    hi = p;
    for r = rows
        for m = 1:nM
            v  = d.(vars(r)){models(m)};
            lo = min(lo, min(v, [], "all"));
            hi = max(hi, max(v, [], "all"));
        end
    end
    s = step.(fiber)(rows(1));
    lims(rows, :) = repmat([floor(lo/s)*s, ceil(hi/s)*s], numel(rows), 1);
    pivs(rows)    = p;
end

%% Figure

panelsW   = nM*L.panelW + (nM-1)*L.gapW;
stackH    = nR*L.panelH + sum(gapAfter);
figSizeIn = [L.left + panelsW + L.cbGap + L.cbW + L.cbLabel, L.top + stackH + L.bottom];

base = cmocean('balance', 256);

[fig, ov] = posterFigure(figSizeIn);

yTop = L.bottom + stackH;
for r = 1:nR
    y    = yTop - r*L.panelH - sum(gapAfter(1:r-1));
    cmap = PivotColormap(base, lims(r,:), pivs(r));

    for m = 1:nM
        a = posterAxes(fig, [L.left + (m-1)*(L.panelW + L.gapW), y, L.panelW, L.panelH], figSizeIn);
        posterHeatmap(a, d.cid{models(m)}, d.t{models(m)}, d.(vars(r)){models(m)}, ...
            compLims.(fiber), tLims, pxPerIn);
        colormap(a, cmap);
        clim(a, lims(r,:));
        posterStyleAxes(a, compLims.(fiber), tTicks, fs);

        if fiber == "a"
            a.XMinorTick = "on";
            a.XAxis.MinorTickValues = nodeTicks;
        end
        if r < nR
            a.XTickLabel = [];
        end
        if m > 1                            % time axis is shared: label once
            a.YTickLabel = [];
        end
        if r == 1
            title(a, modelName(m));
        end
    end

    posterColorbar(fig, [L.left + panelsW + L.cbGap, y, L.cbW, L.panelH], figSizeIn, ...
        cmap, lims(r,:), unique([lims(r,1), pivs(r), lims(r,2)]), labels(r), fs);
end

% Shared labels, drawn once on the overlay (inches)
xc = L.left + panelsW/2;
text(ov, xc, figSizeIn(2) - 0.25, fiberName.(fiber), "FontSize", fs + 2, ...
    "FontWeight", "bold", "HorizontalAlignment", "center");
text(ov, xc, 0.2, "Compartment (rel. to center)", "FontSize", fs, ...
    "HorizontalAlignment", "center");
text(ov, 0.2, L.bottom + stackH/2, "Time (s)", "FontSize", fs, ...
    "Rotation", 90, "HorizontalAlignment", "center");

posterExport(fig, fullfile(exportDir, exportName), figSizeIn, pngDpi);

%% Local functions

function cmap = PivotColormap(full, lims, pivot)
    % Crop a diverging colormap so its center (white) lands on pivot and a
    % unit change is the same color step on both sides; the side with the
    % larger excursion reaches full saturation.
    n    = size(full, 1);
    mid  = (n + 1) / 2;
    half = max(pivot - lims(1), lims(2) - pivot);
    idx  = linspace(mid - (pivot - lims(1))/half*(mid - 1), ...
                    mid + (lims(2) - pivot)/half*(mid - 1), n);
    idx  = min(max(idx, 1), n);
    cmap = interp1(1:n, full, idx(:));
end
