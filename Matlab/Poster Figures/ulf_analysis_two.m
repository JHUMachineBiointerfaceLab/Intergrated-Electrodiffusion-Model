clc;
close all;
clear all;

addpath('./Figures-Ours/utils');
addpath(fullfile(fileparts(mfilename("fullpath")), "utils"));   % posterExport

%% Export settings

exportDir  = fullfile(pwd, "exports");   % created if it doesn't exist
figWidthIn = 10;                         % exported width (inches)
figAspect  = 2;                          % width : height  (2 = 2:1 landscape)
figSizeIn  = [figWidthIn, figWidthIn / figAspect];
pngDpi     = 900;

% Heatmap image resolution: enough pixels for printPpi when the WHOLE figure
% is printed at up to maxPrintWidthIn wide (scale up in Inkscape freely to
% that width). Larger = bigger PDF.
maxPrintWidthIn = 24;
printPpi        = 600;
pxPerFigInch    = printPpi * maxPrintWidthIn / figWidthIn;

%%

data_path = getenv('DATA_PATH');
if isempty(data_path)
    projectDir = extractBefore(pwd, 'Matlab');
    % data_path = fullfile(projectDir, 'experiments', 'Bellinger-ULF-Shell-Control');
    data_path = fullfile(projectDir, 'experiments', 'Bellinger-ULF-Shell');
end

ulf = LoadExp(data_path);
[geom, neuron, ours] = getCompartments(true);

%%

tV = LoadVar("/t", ulf.path, "Vm");
tC = LoadVar("/t", ulf.path, "Conc");
Ve = LoadVar("/Ve", ulf.path, "Conc", ulf.cids == 226);
Vend = LoadVar("/V", ulf.path, "Vm", ulf.cids == 446);

% Checkpoint data
t = LoadChkptDump("/t", ulf.path);
EmK = LoadChkptDump("/EmK", ulf.path);
slowK_s = LoadChkptDump("/slowK.s", ulf.path);

Ks = LoadChkptDump("/Ks", ulf.path);
Kp = LoadChkptDump("/Kp", ulf.path);
Ki = LoadChkptDump("/Ki", ulf.path);

Nas = LoadChkptDump("/Nas", ulf.path);
Nap = LoadChkptDump("/Nap", ulf.path);
Nai = LoadChkptDump("/Nai", ulf.path);

all_nr = find(ours.axonpat == "node");
center_nr_where = (length(all_nr)+1)/2;
prox_nr = all_nr(center_nr_where - 2);

xEdge = [0 cumsum(ours.a.w)];

%%

% Publication time window and unit conversion (simulation time is in ms)
tMaxMs = 11.5e5;
ms2min = 1 / 6e4;

kC = tC <= tMaxMs;      % crop data (not just xlim) so y auto-limits fit
kV = tV <= tMaxMs;      % the visible window
kT = t  <= tMaxMs;
tEndMin = min([tMaxMs, tC(end), tV(end), t(end)]) * ms2min;   % x-axis end

% Extracellular space is purely resistive, so Ve is proportional to the
% stimulus current: rescale to the amplitude actually used.
stimAmp = 700;
stimI = Ve * (stimAmp / max(abs(Ve), [], "omitmissing"));

% Line colors; each y-axis is colored to match its line
cI = [0.30 0.30 0.30];      % stimulus current      (top)
cV = [0.00 0.45 0.74];      % V_m at end of axon    (zooms)
cE = [0.00 0.50 0.50];      % E_mK (teal)           (bottom, left)
cS = [0.49 0.18 0.56];      % slowK s gate          (bottom, right)

% Callout windows: [start end] in MINUTES, one row per window. Leave empty
% to draw the figure without the zoom row.
zoomWin  = [ 0.02  0.06 ;
             1.0  1.2 ;
            16.0 16.2 ;
            18.6 18.8];
zoomName = ["Before stimulation", "Cross-over conduction", "Complete block", "Post-Stimulation"];
% One light background color per window (same tint in the zoom panel and
% on its interval in the full trace). Add rows if you use more windows.
zoomColor = [0.85 0.91 1.00;    % blue
             1.00 0.89 0.78;    % orange
             0.87 0.96 0.85;    % green
             0.94 0.87 0.98];   % purple

nZ   = size(zoomWin, 1);
axZ  = gobjects(0, 1);

%% Figure 1: stimulus current, V_m callouts, E_mK + SlowK.s

fig1 = SizedFigure(figSizeIn);
tlo = tiledlayout(fig1, 2 + (nZ > 0), 1, ...  % rows: current / callouts / E_mK
    "TileSpacing", "tight", "Padding", "tight");
ax = gobjects(2, 1);

% --- Row 1: stimulus current, with the callout intervals shaded ---
% Bands are drawn first so they sit behind the trace.
ax(1) = nexttile(tlo, 1);
xlim(ax(1), [0 tEndMin]);
hold(ax(1), "on")

% Short windows are sub-pixel on a ~20 min axis, so each band is drawn at
% least minBandFrac of the axis wide (centered on its window).
minBandFrac = 0.005;
hb1 = AddBands(ax(1), zoomWin, zoomColor, minBandFrac, ...
    [min(stimI(kC)) max(stimI(kC))]);

plot(ax(1), tC(kC) * ms2min, stimI(kC), "Color", cI);
ylabel(ax(1), "Current (" + char(181) + "A)")     % char(181) = micro sign (imports as text)
StretchBands(ax(1), hb1);
hold(ax(1), "off")
title(ax(1), "ULF Electrode Current")
% no x-label here: same linked time axis as the bottom row

% Shared V_m limits for all callouts (5% padding around the plotted range)
yv  = [min(Vend(kV)) max(Vend(kV))];
ylV = yv + [-1 1] * 0.05 * diff(yv);

% --- Row 2: callouts, in a nested layout so the row gets one shared title,
% one shared x-label, and y tick labels only on the first panel ---
if nZ > 0
    tli = tiledlayout(tlo, 1, nZ, "TileSpacing", "tight", "Padding", "tight");
    tli.Layout.Tile = 2;
    axZ = gobjects(nZ, 1);
    for k = 1:nZ
        c = zoomColor(1 + mod(k - 1, size(zoomColor, 1)), :);
        w = zoomWin(k, :);          % minutes

        % Zoom panel: real simulation time (min), same V_m limits throughout
        axZ(k) = nexttile(tli);
        in = tV >= w(1) / ms2min & tV <= w(2) / ms2min;
        plot(axZ(k), tV(in) * ms2min, Vend(in), "Color", cV)
        xlim(axZ(k), w);
        ylim(axZ(k), ylV);
        axZ(k).Color = c;

        % Three ticks (start, middle, end) with just enough decimals that
        % each label is the exact tick value
        tk = linspace(w(1), w(2), 3);
        d = 0;
        while d < 8 && any(abs(round(tk, d) - tk) > 1e-9 * max(1, abs(tk(end))))
            d = d + 1;
        end
        xticks(axZ(k), tk);
        xtickformat(axZ(k), "%." + d + "f");

        if k <= numel(zoomName)
            title(axZ(k), zoomName(k))
        end
    end
    ylabel(axZ(1), "V_m (mV)");
    set(axZ(2:end), "YTickLabel", []);          % shared limits, so label once
    set(axZ, "Box", "off", "FontSize", 11);

    % Match the axes' own title/label styling (axes titles are bold, 1.1x)
    tt = title(tli, "End-of-axon V_m");
    tt.FontSize = 11;
    tt.FontWeight = "bold";
end

% --- Last row: E_mK (line) and slowK s on the positive plateau (scatter) ---
% s is saved more sparsely than the stimulus, so each s sample is classified
% by the stimulus value at its own timestamp. A sample counts as "on the
% positive plateau" if the current there is >= plateauFrac of the positive
% peak. With plateauPick = "last", only the last such sample in each
% plateau is kept (one point per cycle, the most settled value); "all"
% keeps every plateau sample.
plateauFrac = 0.95;
plateauPick = "last";

onPlat = stimI(:) >= plateauFrac * max(stimI);
platID = cumsum([onPlat(1); diff(onPlat) == 1]) .* onPlat;   % 0 = off plateau
tSampID = interp1(tC(:), platID, t(:), "previous", 0);       % plateau of each s sample

sel = find(tSampID > 0 & kT(:));
if plateauPick == "last"
    [~, iLast] = unique(tSampID(sel), "last");
    sel = sel(iLast);
end

ax(2) = nexttile(tlo, 2 + (nZ > 0));
xlim(ax(2), [0 tEndMin]);
yyaxis(ax(2), "left")
hold(ax(2), "on")
hb2 = AddBands(ax(2), zoomWin, zoomColor, minBandFrac, ...
    [min(EmK(kT, prox_nr)) max(EmK(kT, prox_nr))]);     % behind E_mK
plot(ax(2), t(kT) * ms2min, EmK(kT, prox_nr), "Color", cE);
ylabel(ax(2), "E_{mK} (mV)")
ax(2).YAxis(1).Color = cE;
StretchBands(ax(2), hb2);
hold(ax(2), "off")
yyaxis(ax(2), "right")
scatter(ax(2), t(sel) * ms2min, slowK_s(sel, prox_nr), 18, cS, "filled");
ylabel(ax(2), "SlowK.s (plateau)")
ax(2).YAxis(2).Color = cS;
title(ax(2), "2 nodes proximal to the electrode: E_{mK} and SlowK.s gate")
xlabel(ax(2), "Time (min)");

linkaxes(ax, "x");
xlim(ax(1), [0 tEndMin]);      % re-assert after linking (linked axes propagate)
set([ax; axZ], "Box", "off", "FontSize", 11, "TitleFontSizeMultiplier", 1);

posterExport(fig1, fullfile(exportDir, "fig_timeseries"), figSizeIn, pngDpi);

%% Figure 2: K (left) / Na (right) heatmaps, one row per space

spaceName = ["s", "p", "i"];
Kmaps  = {Ks,  Kp,  Ki};
Namaps = {Nas, Nap, Nai};

% Shared color scale: every panel is centered on its own starting value, and
% the same CHANGE (mM) maps to the same color in all six panels. D is the
% largest |change from start| across all panels.
%   colorExtent = "data": each colorbar covers only its own panel's range
%                         (no impossible values, e.g. negative [K]_s)
%   colorExtent = "full": every colorbar spans start +/- D exactly
colorExtent = "data";

allMaps = [Kmaps, Namaps];
D = 0;
for k = 1:numel(allMaps)
    v  = allMaps{k}(kT, :);
    p0 = mean(v(1, :), "omitmissing");
    D  = max(D, max(abs(v - p0), [], "all", "omitmissing"));
end

fig2 = SizedFigure(figSizeIn);
tl = tiledlayout(3, 2);
ax = gobjects(3, 2);

for r = 1:3     % tiles fill row-wise: (r,1) then (r,2)
    ax(r,1) = nexttile;
    cb = PlotChkptVar(ax(r,1), t(kT), Kmaps{r}(kT,:), xEdge, [], pxPerFigInch, D, colorExtent);
    cb.Label.String = "mM";
    title(ax(r,1), "[K]_" + spaceName(r))

    ax(r,2) = nexttile;
    cb = PlotChkptVar(ax(r,2), t(kT), Namaps{r}(kT,:), xEdge, [], pxPerFigInch, D, colorExtent);
    cb.Label.String = "mM";
    title(ax(r,2), "[Na]_" + spaceName(r))
end

% One shared set of axis labels instead of six repeated ones
for k = 1:numel(ax)
    xlabel(ax(k), "");
    ylabel(ax(k), "");
end
set(ax(1:end-1, :), "XTickLabel", []);
set(ax(:, 2:end),   "YTickLabel", []);
xlabel(tl, "X Coordinate (" + char(181) + "m)");
ylabel(tl, "Time (min)");

linkaxes(ax, "xyz");
viewLink = linkprop(ax(:), { ...
    "CameraPosition", ...
    "CameraTarget", ...
    "CameraUpVector", ...
    "CameraViewAngle" ...
});

posterExport(fig2, fullfile(exportDir, "fig_heatmaps"), figSizeIn, pngDpi);

%% Local functions

function fig = SizedFigure(sizeIn)
    % Figure whose on-screen size equals the exported size, so the layout,
    % font sizes and line widths you see are exactly what gets exported.
    fig = figure("Units", "inches", "Color", "w");
    fig.Position(3:4) = sizeIn;
end


function [var] = LoadChkptDump(name, root)

    loggerDir = fullfile(root, 'output', 'checkpoints');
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

function cb = PlotChkptVar(ax, t, var, xEdge, pivot, pxPerFigInch, halfSpan, extent)
    % pivot (optional): value mapped to the neutral (white) color.
    %   Default = mean of the first time step (the initial value).
    % pxPerFigInch (optional): image pixels per inch of the axes' on-screen
    %   (= exported) size. Default 300.
    % halfSpan (optional): change from pivot that reaches full color. Pass
    %   the same value to several panels to give them a common scale.
    %   Default = this panel's own largest change.
    % extent (optional): "data" (default) = colorbar covers only the drawn
    %   range; "full" = colorbar spans pivot +/- halfSpan.
    % t is passed in ms and plotted in minutes.
    %
    % Drawn as an IMAGE, not a surf: in a vector PDF a surf becomes one
    % shape per cell (tens of MB), while an image is embedded as a single
    % compressed bitmap; axes, ticks and text stay vector. The compartments
    % (non-uniform widths) and time bins are sampled at pixel centers, so
    % each pixel shows the cell under its center.

    if nargin < 6 || isempty(pxPerFigInch)
        pxPerFigInch = 300;
    end

    % Pixel grid from the axes' physical size in the figure
    drawnow;
    oldUnits = ax.Units;
    ax.Units = "inches";
    axSizeIn = ax.InnerPosition(3:4);
    ax.Units = oldUnits;
    nPix = max(ceil(axSizeIn * pxPerFigInch), [2 2]);

    t = t / 6e4;

    % Spatial and temporal edges
    dt = diff(t);

    tEdge = [ ...
        t(1) - dt(1)/2;
        (t(1:end-1) + t(2:end))/2;
        t(end) + dt(end)/2 ...
    ];

    % Pixel centers spanning the data extent exactly
    xPix = xEdge(1) + (0.5:nPix(1)) * (xEdge(end) - xEdge(1)) / nPix(1);
    tPix = tEdge(1) + (0.5:nPix(2)) * (tEdge(end) - tEdge(1)) / nPix(2);

    col = discretize(xPix, xEdge);      % compartment under each pixel column
    row = discretize(tPix, tEdge);      % time step under each pixel row
    C = var(row, col);

    image(ax, "XData", xPix([1 end]), "YData", tPix([1 end]), ...
        "CData", C, "CDataMapping", "scaled", "AlphaData", ~isnan(C));
    axis(ax, 'ij');

    % Constrain axes to the plotted data (auto limits pad out to round ticks)
    xlim(ax, xEdge([1 end]));
    ylim(ax, tEdge([1 end]));

    xlabel(ax, ['X Coordinate (' char(181) 'm)']);
    ylabel(ax, 'Simulation Time (min)');
    cb = colorbar(ax);

    if nargin < 5 || isempty(pivot)
        pivot = mean(var(1, :), 'omitmissing');
    end

    % Color limits = range of what is actually DRAWN (always including the
    % pivot), so the colorbar never claims values that aren't visible, e.g.
    % compartments narrower than a pixel that the image doesn't show.
    lo = min(min(C, [], "all", "omitmissing"), pivot);
    hi = max(max(C, [], "all", "omitmissing"), pivot);

    if nargin < 7 || isempty(halfSpan)
        halfSpan = max(pivot - lo, hi - pivot);
    end
    if nargin >= 8 && extent == "full"
        lo = pivot - halfSpan;
        hi = pivot + halfSpan;
    end

    if hi > lo
        clim(ax, [lo hi]);
        colormap(ax, PivotColormap('balance', 255, [lo hi], pivot, halfSpan));
        AddPivotTick(cb, pivot);
    else
        colormap(ax, cmocean('balance', 255));
    end
end

function cmap = PivotColormap(name, n, lims, pivot, halfSpan)
    % Diverging colormap with the neutral color at 'pivot' and the SAME
    % color change per unit value on both sides. A change of halfSpan from
    % the pivot reaches full saturation; colors beyond lims are cropped off.
    % Default halfSpan: the larger excursion within lims (that side reaches
    % full saturation).
    full = cmocean(name, n);
    mid = (n + 1) / 2;
    if nargin < 5 || isempty(halfSpan)
        halfSpan = max(pivot - lims(1), lims(2) - pivot);
    end
    halfSpan = max(halfSpan, max(pivot - lims(1), lims(2) - pivot));
    loFrac = (pivot - lims(1)) / halfSpan;
    hiFrac = (lims(2) - pivot) / halfSpan;
    idx = linspace(mid - loFrac*(mid - 1), mid + hiFrac*(mid - 1), n);
    idx = min(max(idx, 1), n);
    cmap = interp1(1:n, full, idx(:));
end

function hb = AddBands(ax, win, colors, minFrac, yInit)
    % Shaded vertical bands for each [start end] row of win (x units of ax).
    % Call BEFORE plotting the data so the bands sit behind it, then call
    % StretchBands once the data has set the y-limits.
    span = diff(xlim(ax));
    hb = gobjects(size(win, 1), 1);
    for k = 1:size(win, 1)
        c = colors(1 + mod(k - 1, size(colors, 1)), :);
        half = max(diff(win(k, :)), minFrac * span) / 2;
        b = mean(win(k, :)) + [-half half];
        hb(k) = patch(ax, b([1 2 2 1]), yInit([1 1 2 2]), c, ...
            "EdgeColor", "none", "HandleVisibility", "off");
    end
end

function StretchBands(ax, hb)
    % Freeze the active y-limits and make the bands span them fully.
    yl = ylim(ax);
    ylim(ax, yl);
    for k = 1:numel(hb)
        hb(k).YData = yl([1 1 2 2]);
    end
end

function AddPivotTick(cb, pivot)
    % Label the pivot (the reference value) on the colorbar, dropping any
    % automatic tick close enough to it that the labels would collide.
    ticks = cb.Ticks;
    ticks(abs(ticks - pivot) < 0.08 * diff(cb.Limits)) = [];
    cb.Ticks = sort([ticks(:).', pivot]);
end