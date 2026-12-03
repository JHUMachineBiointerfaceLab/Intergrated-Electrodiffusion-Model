% Poster version of paper Figure 4, last two rows: cumulative K+ influx to
% the middle intra-axonal compartment of the C-fiber during DC block, for
% the Modified NEURON model (left) and our IEM (right).
%   Row 1  by transport mechanism: membrane current Im, longitudinal current
%          Ii, longitudinal diffusion Ji (Modified NEURON only; the IEM's Ii
%          is the full longitudinal electrodiffusion term)
%   Row 2  net: from the stored concentration change (black) vs. the sum of
%          the transport terms (red, dashed so it shows where they coincide).
%          The paper's Im + Ji curve is left out.
%
% Units: compartments' worth, i.e. influx divided by the compartment's
% resting K+ content (volume info.voli x resting [K+]_i info.Ki0, the same
% volume the paper used to compute these in fmol). All panels share one
% y scale.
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
exportName = "fig_dc_k_influx_breakdown";

pngDpi = 900;
fs     = 11;        % font size (pt)
lw     = 1.5;       % line width (pt), as in the paper
nPlot  = 2000;      % points per curve (curves are smooth)

fiber     = "c";
models    = [2, 3];     % data_middleK cells: 1 = original NEURON, 2 = modified NEURON, 3 = IEM
modelName = ["Modified NEURON", "IEM"];
dyn       = ["original", "modified", "integrated"];   % info.dynamics for each model index

tLims  = [0 45];    % s
tTicks = 0:15:45;
yStep  = 2;         % shared y limits round outward to multiples of this
yTick  = 4;         % y tick spacing

yLabels = {{"K^+ influx", "(compartments' worth)"}, ...
           {"Net K^+ influx", "(compartments' worth)"}};
lgdTitles = ["By transport mechanism", "Net influx"];

% Line colors (the paper's constants.colors.m / .i)
cM  = [233 84 140] / 255;   % membrane
cI  = [103 89 161] / 255;   % intra-axonal (longitudinal)
red = [0.85 0 0];

% Layout (inches) on a fixed 10 x 5 in page; panel height fills the rest
figSizeIn = [10 5];
L = struct("left", 1.0, "top", 0.45, "bottom", 0.6, ...
    "panelW", 3.25, "gapW", 0.35, "gapH", 0.35, "lgdGap", 0.15);
L.panelH = (figSizeIn(2) - L.top - L.bottom - L.gapH) / 2;

%% Load (and convert fmol -> compartments' worth)

if ~isfile(dataFile)
    error("Data file not found: %s", dataFile);
end
S = load(dataFile, "data", "info");
d = S.data.dc.(fiber);

nM = numel(models);
c  = struct("t", {}, "Im", {}, "Ii", {}, "Ji", {}, "Ki", {});
for m = 1:nM
    k    = models(m);
    row  = d.incl_idx(S.info.dynamics(d.incl_idx) == dyn(k));
    voli = S.info.voli{row};                        % um^3
    vol  = voli(S.info.mid3id{row}(2) + 1);         % middle compartment (0-based id)
    rest = S.info.Ki0(row) * vol * 1e-3;            % resting K+ content (fmol)

    % Evenly spaced in time (the IEM log is not uniformly sampled)
    [tu, iu] = unique(d.t{k});
    idx = iu(unique(interp1(tu, 1:numel(tu), linspace(tu(1), tu(end), nPlot), "nearest")));

    c(m).t  = d.t{k}(idx);
    c(m).Im = d.Im_delNk{k}(idx) / rest;
    c(m).Ii = sum(d.Ii_delNk{k}(idx, :), 2) / rest;     % both faces of the compartment
    if isempty(d.Ji_delNk{k})
        c(m).Ji = [];
    else
        c(m).Ji = sum(d.Ji_delNk{k}(idx, :), 2) / rest;
    end
    c(m).Ki = d.Ki_delNk{k}(idx) / rest;

    sumT = c(m).Im + c(m).Ii;
    if ~isempty(c(m).Ji), sumT = sumT + c(m).Ji; end
    c(m).sum = sumT;
    jiEnd = 0;
    if ~isempty(c(m).Ji), jiEnd = c(m).Ji(end); end
    fprintf("%s at %.0f s: Im %+.2f, Ii %+.2f, Ji %+.2f, stored %+.3f, sum %+.2f (compartments' worth; rest = %.2f fmol)\n", ...
        modelName(m), c(m).t(end), c(m).Im(end), c(m).Ii(end), jiEnd, ...
        c(m).Ki(end), c(m).sum(end), rest);
end

vals  = [vertcat(c.Im); vertcat(c.Ii); vertcat(c.Ji); vertcat(c.Ki); vertcat(c.sum)];
yLims = [min(floor(min(vals) / yStep) * yStep, -yStep), max(ceil(max(vals) / yStep) * yStep, yStep)];

%% Figure

[fig, ~] = posterFigure(figSizeIn);
ax = gobjects(2, nM);
hLeg = cell(2, 1);

for r = 1:2
    y = L.bottom + (2 - r)*(L.panelH + L.gapH);
    for m = 1:nM
        a = posterAxes(fig, [L.left + (m-1)*(L.panelW + L.gapW), y, L.panelW, L.panelH], figSizeIn);
        hold(a, "on");
        yline(a, 0, "Color", [0.7 0.7 0.7], "LineWidth", 0.5, "HandleVisibility", "off");

        if r == 1
            h = plot(a, c(m).t, c(m).Im, "-", "Color", cM, "LineWidth", lw);
            h(2) = plot(a, c(m).t, c(m).Ii, "-", "Color", cI, "LineWidth", lw);
            if ~isempty(c(m).Ji)
                h(3) = plot(a, c(m).t, c(m).Ji, "--", "Color", cI, "LineWidth", lw);
            end
        else
            h = plot(a, c(m).t, c(m).Ki, "-", "Color", "k", "LineWidth", lw);
            h(2) = plot(a, c(m).t, c(m).sum, "--", "Color", red, "LineWidth", lw);
        end
        if numel(h) > numel(hLeg{r}), hLeg{r} = h; end     % legend from the fullest panel

        xlim(a, tLims);
        ylim(a, yLims);
        a.XTick = tTicks;
        a.YTick = ceil(yLims(1)/yTick)*yTick : yTick : yLims(2);
        a.TickDir = "out";
        a.Box = "off";
        a.FontSize = fs;
        a.TitleFontSizeMultiplier = 1;
        a.Toolbar = [];

        if r == 1
            title(a, modelName(m));
            a.XTickLabel = [];
        else
            xlabel(a, "Time (s)");
        end
        if m == 1
            ylabel(a, yLabels{r});
        else
            a.YTickLabel = [];
        end
        ax(r, m) = a;
    end
end

% One legend per row, to the right of the IEM column, centered on the row
names = {["I_m (membrane)", "I_i (longitudinal current)", "J_i (longitudinal diffusion)"], ...
         ["Model [K^+]_i", "Sum of transport terms"]};
for r = 1:2
    lgd = legend(ax(r, nM), hLeg{r}, names{r}(1:numel(hLeg{r})), ...
        "Box", "off", "FontSize", fs);
    lgd.ItemTokenSize = [24 18];
    title(lgd, lgdTitles(r));
    lgd.Units = "normalized";
    drawnow;
    p  = lgd.Position;
    xIn = L.left + nM*L.panelW + (nM-1)*L.gapW + L.lgdGap;
    yIn = L.bottom + (2 - r)*(L.panelH + L.gapH) + L.panelH/2;
    lgd.Position = [xIn / figSizeIn(1), yIn / figSizeIn(2) - p(4)/2, p(3), p(4)];
end

posterExport(fig, fullfile(exportDir, exportName), figSizeIn, pngDpi);
