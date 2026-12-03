function [fig, axs] = OurVarHeatmap(experiments, name, logger, fig_title)

    fig = figure("Name", fig_title);
    axs = gobjects(numel(experiments), 1);
    tiledlayout(1, numel(experiments));

    minVal = 999999999;
    maxVal = -minVal;

    for i = 1:numel(experiments)
        config = experiments(i);
        axs(i) = nexttile;

        t = LoadVar("/t", config.path, logger);
        var = LoadVar("/" + name, config.path, logger);
        
        [X,Y] = meshgrid(config.geom.fiber.xC, t);
        surf(X, Y, var, var);
        shading flat;
        axis ij;
        view(axs(i), 2);
        colorbar;
        title(config.exp.config.name + " - " + name)
        xlabel('X Coordinate (cm)')
        ylabel('Simulation Time (ms)')
        
        minVal = min(minVal, min(var, [], "all"));
        maxVal = max(maxVal, max(var, [], "all"));
    end

    linkaxes(axs, "xyz");
    viewLink = linkprop(axs, { ...
        "CameraPosition", ...
        "CameraTarget", ...
        "CameraUpVector", ...
        "CameraViewAngle" ...
    });
    
    % Store the link object so it survives after this function returns
    setappdata(fig, "ViewLink", viewLink);
    
    for ax = axs
        clim(ax, [minVal maxVal]);
    end

end