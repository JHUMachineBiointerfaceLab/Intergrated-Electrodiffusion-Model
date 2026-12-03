function ax = posterAxes(fig, posIn, sizeIn)
% POSTERAXES  Axes at posIn = [x y w h] inches from the figure's
% bottom-left, on a page of sizeIn = [w h] inches. Placed in normalized
% units, so the layout scales with the window if the OS caps the figure at
% the screen size, and printing still renders the page at sizeIn. No
% background fill, so images posterExport puts underneath stay visible.

    ax = axes(fig, "Units", "normalized", "Position", posIn ./ [sizeIn sizeIn], ...
        "Color", "none");
    ax.UserData.posterSizeIn = posIn(3:4);
end
