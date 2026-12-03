function [ax] = generate_timeseries_potential_and_concentration_plots(data)

figure
tiledlayout(2, 3, "TileIndexing","columnmajor")
for m = 1:3
    if m < 3
        del = 0.98;
    else
        del = 0;
    end
    nexttile
    plot(data.t{m}+del, data.Vp{m})

    nexttile
    plot(data.t{m}+del, data.Vi{m})
end

ax = findobj(gcf, "Type", "axes");
linkaxes(ax, 'x')
end