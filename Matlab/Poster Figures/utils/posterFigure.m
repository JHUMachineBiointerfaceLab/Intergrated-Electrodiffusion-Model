function [fig, ov] = posterFigure(sizeIn)
% POSTERFIGURE  Figure sized to the exported page (sizeIn = [w h] inches),
% plus an invisible full-figure overlay axes whose data units are inches
% from the bottom-left, for free-floating shared labels.

    fig = figure("Units", "inches", "Color", "w");
    fig.Position(3:4) = sizeIn;

    ov = axes(fig, "Units", "normalized", "Position", [0 0 1 1], ...
        "XLim", [0 sizeIn(1)], "YLim", [0 sizeIn(2)], ...
        "Visible", "off", "HitTest", "off");
end
