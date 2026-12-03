function [fig, axs] = OurVarTimeseries(experiments, name, logger, fig_title)

    fig = figure("Name", fig_title);
    axs = gobjects(numel(experiments), 1);
    tiledlayout(numel(experiments), 1);

    for i = 1:numel(experiments)
        config = experiments(i);
        axs(i) = nexttile;

        t = LoadVar("/t", config.path, logger);
        var = LoadVar("/" + name, config.path, logger);
        plot(t, var(:, config.selector));
        xlabel('Simulation Time (ms)')
        title(config.exp.config.name + " - " + name)
        grid on
        box off
        legend(config.labels)
    end

    linkaxes(axs, "x");

end