% Poster figure: electrode current during the DC block simulation (a
% constant 500 uA for the whole 45 s). Same page size, panel position, time
% axis and fonts as dc_k_influx.m, so the two line up on the poster.
%
% Paths are relative to this script, so it runs from any folder. The PDF
% needs Inkscape (see utils/posterExport.m), otherwise use the SVG.

clc;
close all;
clearvars;

%% Settings

scriptDir  = fileparts(mfilename("fullpath"));
matlabDir  = fileparts(scriptDir);
addpath(fullfile(scriptDir, "utils"));

exportDir  = fullfile(matlabDir, "exports");   % created if it doesn't exist
exportName = "fig_dc_stim_current";

pngDpi = 900;
fs     = 11;                    % font size (pt)
lw     = 1.5;                   % line width (pt)
color  = [0.30 0.30 0.30];      % stimulus color used in ulf_analysis_two.m

stimAmp = 500;                  % uA, DC electrode current (experiments/Tiger-DC/exp.json)

tLims  = [0 45];                % s
tTicks = 0:15:45;
yLims  = [0 600];               % uA
yTicks = 0:250:500;

% Layout (inches), identical to dc_k_influx.m
L = struct("left", 0.8, "right", 0.2, "top", 0.45, "bottom", 0.6, ...
    "panelW", 3.4, "panelH", 2.2);

%% Figure

figSizeIn = [L.left + L.panelW + L.right, L.bottom + L.panelH + L.top];
[fig, ~]  = posterFigure(figSizeIn);
ax = posterAxes(fig, [L.left, L.bottom, L.panelW, L.panelH], figSizeIn);

plot(ax, tLims, [stimAmp stimAmp], "-", "Color", color, "LineWidth", lw);

xlim(ax, tLims);
ylim(ax, yLims);
ax.XTick = tTicks;
ax.YTick = yTicks;
ax.TickDir = "out";
ax.Box = "off";
ax.FontSize = fs;
ax.TitleFontSizeMultiplier = 1;
ax.Toolbar = [];

xlabel(ax, "Time (s)");
ylabel(ax, "Current (" + char(181) + "A)");   % char(181) = micro sign
title(ax, "DC electrode current");

posterExport(fig, fullfile(exportDir, exportName), figSizeIn, pngDpi);
