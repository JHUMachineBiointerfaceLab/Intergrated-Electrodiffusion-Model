% Poster version of paper Figure 4, last row, middle panel: net cumulative
% K+ influx to the middle intra-axonal compartment of the C-fiber during DC
% block, Modified NEURON model.
%
% Two ways of counting the K+ that entered the compartment, which diverge:
%   black   from its concentration change (what the model stored)
%   red     Im + Ii + Ji: membrane current + longitudinal current +
%           longitudinal diffusion (everything that should move K+)
% (The paper's third curve, Im + Ji, lies on top of the black one and is
% left out.)
%
% Units: net influx relative to the compartment's resting K+ content, i.e.
% how many compartment volumes at the resting [K+]_i have been moved in
% (+) or out (-). -1 = every K+ ion the compartment held at rest. The
% paper's fmol values are divided by the compartment volume (info.voli,
% the same volume the paper used to turn concentration change into fmol)
% and by the resting [K+]_i (info.Ki0). The shaded band marks +/-1, the
% physically reasonable range (labeled in Inkscape); the red end point is
% also labeled in mM.
%
% Uses the same processed data as the paper figure
% (Final Figure Scripts/data_middleK.mat, made by
% load_and_save_figure_data.m). Paths are relative to this script, so it
% runs from any folder. The PDF needs Inkscape (see utils/posterExport.m),
% otherwise use the SVG.

clc;
close all;
clearvars;

%% Settings

scriptDir  = fileparts(mfilename("fullpath"));
matlabDir  = fileparts(scriptDir);
addpath(fullfile(scriptDir, "utils"));

dataFile   = fullfile(matlabDir, "Final Figure Scripts", "data_middleK.mat");
exportDir  = fullfile(matlabDir, "exports");   % created if it doesn't exist
exportName = "fig_dc_k_influx";

pngDpi = 900;
fs     = 11;        % font size (pt)
lw     = 1.5;       % line width (pt), as in the paper
nPlot  = 2000;      % points per curve (data has ~660k samples; curves are smooth)

fiber = "c";
model = 2;          % data_middleK cells: 1 = original NEURON, 2 = modified NEURON, 3 = IEM

tLims  = [0 45];    % s
tTicks = 0:15:45;
yTick  = 4;         % y tick spacing (x resting content)
yTop   = 2;         % room above the +1 limit
yLabel = "Net K^+ influx (compartments' worth)";   % 1 = the compartment's resting K+ content

% Layout (inches). The figure size is built from these, so the exported
% page is exactly this size.
L = struct("left", 0.8, "right", 0.2, "top", 0.45, "bottom", 0.6, ...
    "panelW", 3.4, "panelH", 2.2);

%% Load

if ~isfile(dataFile)
    error("Data file not found: %s", dataFile);
end
S = load(dataFile, "data", "info");
d = S.data.dc.(fiber);

% Middle compartment volume and resting [K+]_i, looked up exactly as
% load_and_save_figure_data.m does when it computes Ki_delNk
dyn  = ["original", "modified", "integrated"];
row  = d.incl_idx(S.info.dynamics(d.incl_idx) == dyn(model));
voli = S.info.voli{row};                    % um^3, per compartment
vol  = voli(S.info.mid3id{row}(2) + 1);     % middle compartment (0-based id)
Ki0  = S.info.Ki0(row);                     % mM
fmolPerMM = vol * 1e-3;                     % mM x um^3 x 1e-3 -> fmol
fmolRest  = Ki0 * fmolPerMM;                % K+ content at rest (fmol)

idx = unique(round(linspace(1, numel(d.t{model}), nPlot)));
t   = d.t{model}(idx);
Ki  = d.Ki_delNk{model}(idx);                   % fmol, stored concentration change
Im  = d.Im_delNk{model}(idx);
Ii  = sum(d.Ii_delNk{model}(idx, :), 2);        % both faces of the compartment
Ji  = sum(d.Ji_delNk{model}(idx, :), 2);
yK  = Ki / fmolRest;                            % x resting content
yC  = (Im + Ii + Ji) / fmolRest;

endMM = yC(end) * Ki0;                          % red end point in mM
fprintf("Middle compartment: %.2f um^3, resting K+ = %.2f fmol (%.1f mM)\n", vol, fmolRest, Ki0);
fprintf("At %.0f s: model %+.3fx (%+.1f mM), Im+Ii+Ji %+.2fx (%+.0f mM)\n", ...
    t(end), yK(end), yK(end)*Ki0, yC(end), endMM);

yLims = [floor(min([yK; yC]) - 0.5), max(yTop, ceil(max([yK; yC])))];

%% Figure

figSizeIn = [L.left + L.panelW + L.right, L.bottom + L.panelH + L.top];
[fig, ~]  = posterFigure(figSizeIn);
ax = posterAxes(fig, [L.left, L.bottom, L.panelW, L.panelH], figSizeIn);
hold(ax, "on");

% Physically reasonable range: at most the whole resting content in or out
gray = [0.45 0.45 0.45];
patch(ax, tLims([1 2 2 1]), [-1 -1 1 1], [0.92 0.92 0.92], ...
    "EdgeColor", "none", "HandleVisibility", "off");
yline(ax, [-1 1], "--", "Color", gray, "LineWidth", 0.75, "HandleVisibility", "off");
yline(ax, 0, "Color", [0.7 0.7 0.7], "LineWidth", 0.5, "HandleVisibility", "off");

red = [0.85 0 0];
h = gobjects(2, 1);
h(1) = plot(ax, t, yK, "-", "Color", "k", "LineWidth", lw);
h(2) = plot(ax, t, yC, "-", "Color", red, "LineWidth", lw);     % paper: ":"

% Red end point, labeled as ratio and as the equivalent concentration
plot(ax, t(end), yC(end), "o", "MarkerSize", 5, "MarkerFaceColor", red, ...
    "MarkerEdgeColor", red, "HandleVisibility", "off");
text(ax, t(end) - 1.2, yC(end), ...
    sprintf("%.1f%s  (%.0f mM)", yC(end), char(215), endMM), ...   % char(215) = multiplication sign
    "Color", red, "FontSize", fs, "FontWeight", "bold", ...
    "HorizontalAlignment", "right", "VerticalAlignment", "middle");

xlim(ax, tLims);
ylim(ax, yLims);
ax.XTick = tTicks;
ax.YTick = -yTick*floor(-yLims(1)/yTick) : yTick : 0;
ax.TickDir = "out";
ax.Box = "off";
ax.FontSize = fs;
ax.TitleFontSizeMultiplier = 1;
ax.Toolbar = [];
ax.Layer = "top";

xlabel(ax, "Time (s)");
ylabel(ax, yLabel);
title(ax, "Modified NEURON: middle compartment");

lgd = legend(ax, h, ["Model [K^+]_i", "From I_m + I_i + J_i"], ...
    "Location", "southwest", "Box", "off", "FontSize", fs);
lgd.ItemTokenSize = [24 18];

posterExport(fig, fullfile(exportDir, exportName), figSizeIn, pngDpi);
