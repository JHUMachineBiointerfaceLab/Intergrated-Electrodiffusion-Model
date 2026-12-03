function im = posterHeatmap(ax, x, t, z, xLims, tLims, pxPerIn)
% POSTERHEATMAP  Heatmap of z (rows = time t, cols = compartment x) drawn
% as an image sampled on a fine pixel grid (pxPerIn pixels per inch of the
% axes), so each pixel shows the cell under its center and cells stay
% crisp when the figure is scaled up. Time runs downward. The image is
% tagged for posterExport, which embeds it at this resolution.

    nPix = max(ceil(ax.UserData.posterSizeIn * pxPerIn), [2 2]);   % set by posterAxes

    x = x(:).';
    t = t(:);
    xEdge = [x(1) - (x(2)-x(1))/2, (x(1:end-1) + x(2:end))/2, x(end) + (x(end)-x(end-1))/2];
    tEdge = [t(1) - (t(2)-t(1))/2; (t(1:end-1) + t(2:end))/2; t(end) + (t(end)-t(end-1))/2];

    xPix = xLims(1) + (0.5:nPix(1)) * diff(xLims) / nPix(1);
    tPix = tLims(1) + (0.5:nPix(2)) * diff(tLims) / nPix(2);
    col  = discretize(xPix, xEdge);
    row  = discretize(tPix, tEdge);

    C = nan(numel(row), numel(col));
    okR = ~isnan(row);
    okC = ~isnan(col);
    C(okR, okC) = z(row(okR), col(okC));

    im = image(ax, "XData", xPix([1 end]), "YData", tPix([1 end]), "CData", C, ...
        "CDataMapping", "scaled", "Tag", "posterImage");
    if any(isnan(C), "all")
        im.AlphaData = ~isnan(C);
    end
    ax.YDir = "reverse";
    xlim(ax, xLims);
    ylim(ax, tLims);
end
