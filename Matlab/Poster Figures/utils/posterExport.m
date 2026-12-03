function posterExport(fig, basePath, sizeIn, pngDpi)
% POSTEREXPORT  Export a poster figure of exactly sizeIn = [w h] inches.
% All text is set to Arial first (MATLAB's default, Helvetica, is not
% installed on Windows, so Inkscape would have to substitute it).
%
% Every figure:
%   basePath.svg  IMPORT THIS ONE into Inkscape. MATLAB's vector SVG, every
%                 label a separate text element; for heatmap figures, every
%                 image is embedded as a plain full-resolution PNG <image>.
%   basePath.png  raster preview (MATLAB)
%   basePath.pdf  for use outside Inkscape. Line plots: MATLAB's own PDF.
%                 Heatmap figures: the SVG converted by Inkscape (if
%                 installed); fine to view or print, but its PDF writer
%                 packs neighboring labels into shared text runs, so
%                 re-importing it into Inkscape fuses them.
%
% Why not MATLAB's own PDF for heatmaps: it re-samples every image to about
% screen resolution (~100 px/in JPEG) and paints it through a tiling
% pattern, which Inkscape shifts and wraps around when the figure is moved
% or scaled. Here every image (and every MATLAB colorbar, swapped for an
% equivalent image axes) is hidden during MATLAB's SVG export and
% re-inserted, at its own resolution and exact position, underneath
% everything else. Works for axes placed by hand or by tiledlayout; keep
% the figure window at sizeIn (not capped by the screen) so the on-screen
% layout is the printed one.

    outDir = fileparts(basePath);
    if ~isfolder(outDir)
        mkdir(outDir);
    end
    % Arial everywhere (axes, tick labels, titles, legends, colorbars,
    % tiledlayout labels, free text), including hidden handles
    set(findall(fig, "-property", "FontName"), "FontName", "Arial");

    drawnow;
    fig.PaperUnits    = "inches";
    fig.PaperSize     = sizeIn;
    fig.PaperPosition = [0 0 sizeIn];

    print(fig, basePath + ".png", "-dpng", "-r" + pngDpi);

    % No images to protect: MATLAB's own SVG and PDF as they are
    hasImages = ~isempty(findobj(fig, "Type", "image", "Visible", "on")) || ...
                ~isempty(findobj(fig, "Type", "colorbar", "Visible", "on"));
    if ~hasImages
        print(fig, basePath + ".svg", "-dsvg", "-vector");
        print(fig, basePath + ".pdf", "-dpdf", "-vector");
        return
    end

    % Swap MATLAB colorbars for image-based stand-ins (removed afterwards)
    cbs    = findobj(fig, "Type", "colorbar", "Visible", "on");
    tmpAx  = gobjects(0);
    for k = 1:numel(cbs)
        tmpAx(end+1) = ColorbarStandIn(fig, cbs(k)); %#ok<AGROW>
    end
    set(cbs, "Visible", "off");
    drawnow;

    % Encode every visible image, with its placement on the page (inches)
    ims  = findobj(fig, "Type", "image", "Visible", "on");
    imgs = struct("posIn", {}, "b64", {});
    for k = 1:numel(ims)
        [rgb, alpha, posIn] = ImageOnPage(ims(k), fig, sizeIn);
        tmp = string(tempname) + ".png";
        imwrite(rgb, tmp, "Alpha", alpha);
        fid = fopen(tmp, "r");
        bytes = fread(fid, Inf, "*uint8");
        fclose(fid);
        delete(tmp);
        imgs(end+1) = struct("posIn", posIn, "b64", string(matlab.net.base64encode(bytes))); %#ok<AGROW>
    end

    % MATLAB SVG without the images and without figure/axes backgrounds
    % (the axes fills would otherwise cover the images inserted below)
    svgFile  = basePath + ".svg";
    allAx    = findobj(fig, "Type", "axes");
    old.vis  = get(ims, {"Visible"});
    old.axC  = get(allAx, {"Color"});
    old.figC = fig.Color;
    old.inv  = fig.InvertHardcopy;
    set(ims, "Visible", "off");
    set(allAx, "Color", "none");
    fig.Color = "none";
    fig.InvertHardcopy = "off";
    restore = onCleanup(@() Restore(fig, ims, allAx, cbs, tmpAx, old));
    print(fig, svgFile, "-dsvg", "-vector");
    clear restore                           % runs Restore now

    % Insert a white page and the images right after the opening <svg> tag,
    % so all of MATLAB's lines and text draw on top of them
    svg = fileread(svgFile);
    tok = regexp(svg, 'viewBox="([^"]*)"', "tokens", "once");
    vb  = sscanf(tok{1}, "%f").';
    u   = vb(3:4) ./ sizeIn;                % SVG units per inch
    ins = string(sprintf('\n<rect x="%g" y="%g" width="%g" height="%g" fill="#ffffff"/>', vb));
    for k = 1:numel(imgs)
        p = imgs(k).posIn;
        ins = ins + sprintf(['\n<image x="%.4f" y="%.4f" width="%.4f" height="%.4f" ' ...
            'preserveAspectRatio="none" xlink:href="data:image/png;base64,%s"/>'], ...
            vb(1) + p(1)*u(1), vb(2) + (sizeIn(2) - p(2) - p(4))*u(2), ...
            p(3)*u(1), p(4)*u(2), imgs(k).b64);
    end
    at  = regexp(svg, '<svg[^>]*>', "end", "once");
    svg = [svg(1:at), char(ins), svg(at+1:end)];
    fid = fopen(svgFile, "w", "n", "UTF-8");
    fwrite(fid, svg, "char");
    fclose(fid);

    % PDF via Inkscape (images stay as plain, lossless image objects)
    pdfFile = basePath + ".pdf";
    ink = FindInkscape();
    if ink == ""
        warning("posterExport:noInkscape", ...
            "Inkscape not found, so no PDF was written. Use %s instead.", svgFile);
        return
    end
    cmd = sprintf('"%s" --export-type=pdf --export-filename="%s" "%s"', ink, pdfFile, svgFile);
    [status, out] = system(cmd);
    if status ~= 0 || ~isfile(pdfFile)
        warning("posterExport:inkscape", "Inkscape PDF conversion failed:\n%s", out);
    end
end

function [rgb, alpha, posIn] = ImageOnPage(im, fig, sizeIn)
    % Colors exactly as MATLAB maps the CData, oriented as seen on the page
    % (row 1 = top), and the image's extent on the page in inches.
    ax   = ancestor(im, "axes");
    C    = double(im.CData);
    nanMask = any(isnan(C), 3);

    if size(C, 3) == 3                      % true color
        rgb = C;
        if isinteger(im.CData)
            rgb = rgb / double(intmax(class(im.CData)));
        end
    else
        cmap = colormap(ax);
        m    = size(cmap, 1);
        if im.CDataMapping == "scaled"
            cl  = ax.CLim;
            idx = fix((C - cl(1)) / (cl(2) - cl(1)) * m) + 1;
        else
            idx = fix(C) + isinteger(im.CData);
        end
        idx = min(max(idx, 1), m);
        idx(nanMask) = 1;
        rgb = ind2rgb(idx, cmap);
    end
    rgb(repmat(nanMask, 1, 1, 3)) = 1;

    alpha = ones(size(nanMask));
    if ~isscalar(im.AlphaData) && isequal(size(im.AlphaData), size(nanMask))
        alpha = double(im.AlphaData);
    end
    alpha(nanMask) = 0;

    % Axes plot box on the page (inches from bottom-left). Pixel positions
    % relative to the figure work for any nesting (e.g. tiledlayout).
    figPx = getpixelposition(fig);
    axPx  = getpixelposition(ax, true);
    axPos = axPx ./ [figPx(3:4) figPx(3:4)] .* [sizeIn sizeIn];

    % Image edges in data units, then as fractions of the axes
    xe = PixelEdges(im.XData, size(C, 2));
    ye = PixelEdges(im.YData, size(C, 1));
    fx = (xe - ax.XLim(1)) / diff(ax.XLim);
    fy = (ye - ax.YLim(1)) / diff(ax.YLim);
    if ax.XDir == "reverse", fx = 1 - fx; end
    if ax.YDir == "reverse", fy = 1 - fy; end
    xIn = axPos(1) + fx * axPos(3);         % [col 1 edge, last col edge]
    yIn = axPos(2) + fy * axPos(4);         % [row 1 edge, last row edge]

    if xIn(1) > xIn(2)
        rgb = fliplr(rgb);
        alpha = fliplr(alpha);
    end
    if yIn(1) < yIn(2)                      % row 1 at the bottom: flip to top
        rgb = flipud(rgb);
        alpha = flipud(alpha);
    end
    posIn = [min(xIn), min(yIn), abs(diff(xIn)), abs(diff(yIn))];
end

function ax = ColorbarStandIn(fig, cb)
    % Axes drawn over a (vertical) MATLAB colorbar: same position, gradient
    % as an image, same limits, ticks, labels and fonts.
    figPx = getpixelposition(fig);
    p     = getpixelposition(cb, true) ./ [figPx(3:4) figPx(3:4)];
    ax    = axes(fig, "Units", "normalized", "Position", p, "Color", "none");

    lims = cb.Limits;
    n    = 1024;
    v    = lims(1) + diff(lims) * ((0.5:n).' / n);
    vertical = ~contains(lower(string(cb.Location)), ["north", "south"]);
    if vertical
        image(ax, "XData", [0.25 0.75], "YData", v([1 end]), "CData", [v v], ...
            "CDataMapping", "scaled");
        xlim(ax, [0 1]);
        ylim(ax, lims);
        tickAx = ax.YAxis;
        ax.XTick = [];
        side = "right";
        if (contains(lower(string(cb.Location)), "west")) == (cb.AxisLocation == "out")
            side = "left";
        end
        ax.YAxisLocation = side;
        if cb.Box == "off", ax.XColor = "none"; end
    else
        image(ax, "XData", v([1 end]), "YData", [0.25 0.75], "CData", [v v].', ...
            "CDataMapping", "scaled");
        xlim(ax, lims);
        ylim(ax, [0 1]);
        tickAx = ax.XAxis;
        ax.YTick = [];
        side = "bottom";
        if (contains(lower(string(cb.Location)), "north")) == (cb.AxisLocation == "out")
            side = "top";
        end
        ax.XAxisLocation = side;
        if cb.Box == "off", ax.YColor = "none"; end
    end
    colormap(ax, cb.Colormap);
    clim(ax, lims);
    ax.YDir = "normal";

    tickAx.TickValues = cb.Ticks;
    tickAx.TickLabels = cb.TickLabels;
    tickAx.TickLabelInterpreter = cb.TickLabelInterpreter;
    tickAx.Color = cb.Color;
    ax.TickDir    = cb.TickDirection;
    ax.TickLength = [cb.TickLength 0];
    ax.FontSize   = cb.FontSize;
    ax.FontName   = cb.FontName;
    ax.LineWidth  = cb.LineWidth;
    ax.Box        = cb.Box;
    ax.Layer      = "top";
    tickAx.Label.String      = cb.Label.String;
    tickAx.Label.FontSize    = cb.Label.FontSize;
    tickAx.Label.Interpreter = cb.Label.Interpreter;
    tickAx.Label.Rotation    = cb.Label.Rotation;
end

function Restore(fig, ims, allAx, cbs, tmpAx, old)
    set(ims, {"Visible"}, old.vis);
    set(allAx, {"Color"}, old.axC);
    fig.Color = old.figC;
    fig.InvertHardcopy = old.inv;
    delete(tmpAx(isgraphics(tmpAx)));
    set(cbs, "Visible", "on");
end

function e = PixelEdges(d, n)
    % Outer edges of an image axis given its XData/YData (pixel centers).
    d = double(d([1 end]));
    if n > 1
        h = (d(2) - d(1)) / (n - 1) / 2;
    else
        h = 0.5;
    end
    e = [d(1) - h, d(2) + h];
end

function ink = FindInkscape()
    cands = ["C:\Program Files\Inkscape\bin\inkscape.com", ...
             "C:\Program Files (x86)\Inkscape\bin\inkscape.com", ...
             "/Applications/Inkscape.app/Contents/MacOS/inkscape", ...
             "/usr/bin/inkscape", "/usr/local/bin/inkscape"];
    ink = "";
    for c = cands
        if isfile(c)
            ink = c;
            return
        end
    end
    if ispc
        [st, out] = system("where inkscape.com");
    else
        [st, out] = system("which inkscape");
    end
    if st == 0
        ink = strtrim(string(splitlines(strtrim(out))));
        ink = ink(1);
    end
end
