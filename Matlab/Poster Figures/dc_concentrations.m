% Poster version of paper Figure 3: change in ion concentrations during DC
% block, Modified NEURON model vs. our IEM, for the C-fiber. Panels match
% dc_driving_forces.m in size. (fibers = "a" shows the A-fiber instead,
% fibers = ["a", "c"] both, side by side.)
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
exportName = "fig_dc_concentrations";

pngDpi  = 900;
pxPerIn = 1200;     % heatmap image pixels per inch of panel
fs      = 11;       % font size (pt)

fibers    = "c";                % one group of columns per fiber, left to right
fiberName = struct("a", "A-Fiber", "c", "C-Fiber");
models    = [2, 3];     % data_checkpoint cells: 1 = original NEURON, 2 = modified NEURON, 3 = IEM
modelName = ["Modified NEURON", "IEM"];

vars    = ["Kp", "Ki", "Nap", "Nai"];
varName = char(916) + ["[K^+]_p", "[K^+]_i", "[Na^+]_p", "[Na^+]_i"];   % char(916) = Delta (real character, not TeX's Symbol font, so it imports as text)

tLims     = [0 45];                     % s
tTicks    = 0:15:45;
compLims  = struct("a", [-110 110], "c", [-229 229]);   % compartment # rel. to center
nodeTicks = -110:11:110;                % A-fiber nodes of Ranvier (minor ticks)

% Layout (inches), same panel geometry as dc_driving_forces.m. The figure
% size is built from these, so the exported page is exactly this size.
L = struct( ...
    "left", 0.8, "top", 0.8, "bottom", 0.7, ...
    "panelW", 2.6, "panelH", 1.0, "gapW", 0.3, "gapH", 0.22, ...
    "cbGap", 0.1, "cbW", 0.14, "cbLabel", 0.85, "groupGap", 0.3);

%% Load

if ~isfile(dataFile)
    error("Data file not found: %s", dataFile);
end
S  = load(dataFile, "data");
dc = S.data.dc;

%% Figure

nF = numel(fibers);
nM = numel(models);
nR = numel(vars);

panelsW   = nM*L.panelW + (nM-1)*L.gapW;
groupW    = panelsW + L.cbGap + L.cbW + L.cbLabel;
stackH    = nR*L.panelH + (nR-1)*L.gapH;
figSizeIn = [L.left + nF*groupW + (nF-1)*L.groupGap, L.top + stackH + L.bottom];

cmap = cmocean('balance', 256);

[fig, ov] = posterFigure(figSizeIn);

for f = 1:nF
    fib = fibers(f);
    x0  = L.left + (f-1)*(groupW + L.groupGap);

    for r = 1:nR
        y = L.bottom + (nR - r)*(L.panelH + L.gapH);

        % Change from the initial value. Each row of a fiber shares one
        % symmetric scale (white = no change), sized to the two models shown.
        z = cell(1, nM);
        for m = 1:nM
            v = dc.(fib).(vars(r)){models(m)};
            z{m} = v - v(1,1);
        end
        lim = NiceLimit(max(cellfun(@(c) max(abs(c), [], "all"), z)));

        for m = 1:nM
            a = posterAxes(fig, [x0 + (m-1)*(L.panelW + L.gapW), y, L.panelW, L.panelH], figSizeIn);
            posterHeatmap(a, dc.(fib).cid{models(m)}, dc.(fib).t{models(m)}, z{m}, ...
                compLims.(fib), tLims, pxPerIn);
            colormap(a, cmap);
            clim(a, [-lim lim]);
            posterStyleAxes(a, compLims.(fib), tTicks, fs);

            if fib == "a"
                a.XMinorTick = "on";
                a.XAxis.MinorTickValues = nodeTicks;
            end
            if r < nR
                a.XTickLabel = [];
            end
            if ~(f == 1 && m == 1)          % time axis is shared: label once
                a.YTickLabel = [];
            end
            if r == 1
                title(a, modelName(m));
            end
        end

        posterColorbar(fig, [x0 + panelsW + L.cbGap, y, L.cbW, L.panelH], figSizeIn, ...
            cmap, [-lim lim], [-lim 0 lim], varName(r) + " (mM)", fs);
    end
end

% Shared labels, drawn once on the overlay (inches)
for f = 1:nF
    xc = L.left + (f-1)*(groupW + L.groupGap) + panelsW/2;
    text(ov, xc, figSizeIn(2) - 0.25, fiberName.(fibers(f)), "FontSize", fs + 2, ...
        "FontWeight", "bold", "HorizontalAlignment", "center");
    text(ov, xc, 0.2, "Compartment (rel. to center)", "FontSize", fs, ...
        "HorizontalAlignment", "center");
end
text(ov, 0.2, L.bottom + stackH/2, "Time (s)", "FontSize", fs, ...
    "Rotation", 90, "HorizontalAlignment", "center");

posterExport(fig, fullfile(exportDir, exportName), figSizeIn, pngDpi);

%% Local functions

function lim = NiceLimit(v)
    % Same rounding as the paper figure: at least 5, else up to a multiple of 10.
    if v <= 5
        lim = 5;
    else
        lim = ceil(v/10)*10;
    end
end
