function prepare_comp_vs_xC_plot(info)

title_str = 'Comparison of Compartment Center Positions for Different Fiber Types with Same Length';

figure(1)
clf

envs = unique(info.environment(:));
fibers = unique(info.fiberType(:));

figure(1)
clf
ax = axes;
ax.NextPlot = "add";

xmin = 0;
xmax = 0;

for j = 1:numel(fibers)
    if fibers(j)=="a"
        lt = "--";
    else
        lt = ':';
    end
    idx = find(info.environment=="nrn" & info.fiberType==fibers(j), 1);

    xC = cell2mat(info.centered_xCs_um(idx)) * 1e-4;
    comp_idx = cell2mat(info.centered_comp_nums(idx));

    xmin = min([xmin min(xC)]);
    xmax = max([xmax max(xC)]);

    plt(j) = plot(ax, xC, comp_idx, "Color",'k',"LineStyle",lt, "LineWidth",2);
    lgd_key{j} = upper(fibers(j))+"-Fiber";
end

title(title_str)
xlabel("x-Position of Compartment Center (cm)", "FontWeight", "bold")
ylabel("Compartment #", "FontWeight", "bold")
lgd = legend(plt, lgd_key);
lgd.Location = "eastoutside";
xlim([xmin xmax])

saveas(gcf,title_str+".png")

end