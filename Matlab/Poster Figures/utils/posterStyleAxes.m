function posterStyleAxes(ax, xLims, tTicks, fs)
% POSTERSTYLEAXES  Shared tick and font styling for heatmap panels.

    ax.XTick      = [xLims(1) 0 xLims(2)];
    ax.YTick      = tTicks;
    ax.TickDir    = "out";
    ax.TickLength = [0.02 0.01];
    ax.Layer      = "top";              % ticks above the image
    ax.Box        = "off";
    ax.FontSize   = fs;
    ax.TitleFontSizeMultiplier = 1;
    ax.Toolbar    = [];
end
