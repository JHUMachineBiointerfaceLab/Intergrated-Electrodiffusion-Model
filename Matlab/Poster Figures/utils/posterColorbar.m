function cbAx = posterColorbar(fig, posIn, sizeIn, cmap, lims, ticks, label, fs)
% POSTERCOLORBAR  Colorbar drawn as its own axes with a gradient image, so
% posterExport embeds it like the heatmaps (MATLAB's colorbar exports as a
% tiling pattern). posIn = [x y w h] in inches from the bottom-left.

    cbAx = posterAxes(fig, posIn, sizeIn);

    n = 1024;
    v = lims(1) + diff(lims) * ((0.5:n).' / n);     % level at each pixel center
    image(cbAx, "XData", [0.25 0.75], "YData", v([1 end]), "CData", [v v], ...
        "CDataMapping", "scaled", "Tag", "posterImage");
    colormap(cbAx, cmap);
    clim(cbAx, lims);
    xlim(cbAx, [0 1]);
    ylim(cbAx, lims);
    cbAx.YDir = "normal";

    cbAx.XTick = [];
    cbAx.XColor = "none";
    cbAx.YAxisLocation = "right";
    cbAx.YTick = ticks;
    cbAx.TickDir = "out";
    cbAx.TickLength = [0.02 0.01];
    cbAx.Layer = "top";
    cbAx.Box = "off";
    cbAx.FontSize = fs;
    cbAx.Toolbar = [];
    ylabel(cbAx, label);
end
