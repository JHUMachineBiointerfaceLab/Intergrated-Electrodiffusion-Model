function ax = plotCheckpointSurface(S, varargin)
% plotCheckpointSurface
%
% Plots a time x compartment surface from S returned by loadCheckpointSurfaceData.
%
% Usage:
%   plotCheckpointSurface(S)
%   plotCheckpointSurface(S, "ViewMode", "heatmap")
%   plotCheckpointSurface(S, "ViewMode", "surface")
%
% The time axis is flipped so 0 ms is at the top.

p = inputParser;
addRequired(p, "S");
addParameter(p, "ViewMode", "heatmap");      % "heatmap" or "surface"
addParameter(p, "ColorMapName", "turbo");
addParameter(p, "TitleText", "");
addParameter(p, "ShowMarkers", false);
addParameter(p, "CLim", []);
parse(p, S, varargin{:});

viewMode = lower(string(p.Results.ViewMode));
colorMapName = string(p.Results.ColorMapName);
titleText = string(p.Results.TitleText);
showMarkers = logical(p.Results.ShowMarkers);
cLim = p.Results.CLim;

X = S.compartments;
Y = S.timesMs;
Z = S.values;

[XX, YY] = meshgrid(X, Y);

if showMarkers
    ax = gca;
    surf(XX, YY, Z, Z, "EdgeColor", [0.6 0.6 0.6], "FaceColor", "interp");
else
    ax = gca;
    surf(XX, YY, Z, Z, "EdgeColor", "none", "FaceColor", "interp");
end

xlabel("Compartment");
ylabel("Time (ms)");
zlabel(string(S.variableName), "Interpreter", "none");

if titleText == ""
    titleText = string(S.fiberName) + " | " + string(S.variableName);
end

title(titleText, "Interpreter", "none");

set(gca, "YDir", "reverse");
axis tight;
grid on;
box on;

try
    colormap(colorMapName);
catch
    warning("Could not apply colormap %s. Using default.", colorMapName);
end

cb = colorbar;
cb.Label.String = char(S.variableName);
cb.Label.Interpreter = "none";

if ~isempty(cLim)
    clim(cLim);
end

if viewMode == "heatmap"
    view(2);
elseif viewMode == "surface"
    view(45, 30);
else
    error("Unknown ViewMode: %s. Use 'heatmap' or 'surface'.", viewMode);
end

end
