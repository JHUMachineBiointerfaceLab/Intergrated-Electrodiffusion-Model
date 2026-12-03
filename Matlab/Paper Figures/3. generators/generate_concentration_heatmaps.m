function [T_main, ax_cell] = generate_concentration_heatmaps(data)

tmax = 0;
for i = 1:numel(data.t)
    tmax = max([tmax max(data.t{i})]);
end

plot_del = true;
plot_cbar = "row";

figure(1)
clf

T_main = tiledlayout(4, 1, "TileIndexing","columnmajor");

T_kp = tiledlayout(T_main, 1, 3);
T_kp.Layout.Tile = 1;
T_ki = tiledlayout(T_main, 1, 3);
T_ki.Layout.Tile = 2;
T_nap = tiledlayout(T_main, 1, 3);
T_nap.Layout.Tile = 3;
T_nai = tiledlayout(T_main, 1, 3);
T_nai.Layout.Tile = 4;

init_z = zeros(4,1);
max_z = zeros(4,3);
min_z = zeros(4,3);

i = 1;
j = 1;

for m = 1:length(data.incl_idx)

    x = data.cid{m};
    y = data.t{m};
    
    kp_ax(j) = nexttile(T_kp);
    z = data.Kp{m};
    init_z(i) = z(1,1);
    if plot_del
        z = z-init_z(i);
    end
    makeSurfPlot(gca, x, y, z,tmax)
    title(data.titles(m))
    subtitle('K_p', "FontWeight","bold")
    
    max_z(i,j) = max(z, [], "all");
    min_z(i,j) = min(z, [], "all");
    
    i = i+1;
    ki_ax(j) = nexttile(T_ki);
    z = data.Ki{m};
    init_z(i) = z(1,1);
    if plot_del
        z = z-init_z(i);
    end
    makeSurfPlot(gca, x, y, z,tmax)
    title("K_i")
    max_z(i,j) = max(z, [], "all");
    min_z(i,j) = min(z, [], "all");
    
    i = i+1;
    nap_ax(j) = nexttile(T_nap);
    z = data.Nap{m};
    init_z(i) = z(1,1);
    if plot_del
        z = z-init_z(i);
    end
    makeSurfPlot(gca, x, y, z,tmax)
    title("Na_p")
    
    max_z(i,j) = max(z, [], "all");
    min_z(i,j) = min(z, [], "all");
    
    i = i+1;
    nai_ax(j) = nexttile(T_nai);
    z = data.Nai{m};
    init_z(i) = z(1,1);
    if plot_del
        z = z-init_z(i);
    end
    makeSurfPlot(gca, x, y, z, tmax)
    title("Na_i")
    
    max_z(i,j) = max(z, [], "all");
    min_z(i,j) = min(z, [], "all");
    
    i = 1;
    j = j+1;
end

% Color Limits and Color Bars
ax_cell = {kp_ax, ki_ax, nap_ax, nai_ax};

if plot_cbar == "plot" 
    makeColorbarsPerPlot(ax_cell, plot_del, init_z, max_z, min_z)
elseif plot_cbar == "row"
    makeColorbarsPerRow(ax_cell, plot_del, init_z, max_z, min_z)
elseif plot_cbar == "all"
    makeColorbarForAll(ax_cell, plot_del, init_z, max_z, min_z)
end
end


%%
function makeSurfPlot(ax, x, y, z, tmax)

axes(ax)
surf(x,y,z, 'EdgeColor','none')
view(2)
ax.YDir = "reverse";

xlim([x(1) x(end)]);
ylim([0, tmax])

xlabel('Compartment Number')
ylabel('Time (s)')

end

%%

function makeColorbarsPerRow(ax_cell, plot_del, init_z, max_z, min_z)
for i = 1:numel(ax_cell)
    setCLimAndMakeRowColorbar(ax_cell{i}, plot_del, init_z(i), max_z(i,:), min_z(i,:));
end
end

function setCLimAndMakeRowColorbar(ax, plot_del, init_z, max_z, min_z)

if plot_del
    init_z = 0;
end
del = max([abs(max_z-init_z), abs(init_z-min_z)]);
if del == 0
    del = 1;
end

climits = [floor(init_z-del) ceil(init_z+del)];

for a = 1:numel(ax)
    clim(ax(a), climits)
end

c = colorbar(ax(2));
c.Layout.Tile = 'east';


if climits(1) < 0 && ~plot_del
    c.Limits = [0 climits(2)];
else
    c.Limits = climits;
end

end

%%
function makeColorbarsPerPlot(ax_cell, plot_del, init_z, max_z, min_z)
for i = 1:numel(ax_cell)
    for j = 1:numel(ax_cell{i})
        setCLimAndMakePlotColorbar(ax_cell{i}(j), plot_del, init_z(i), max_z(i,j), min_z(i,j));
    end
end
end

function setCLimAndMakePlotColorbar(ax, plot_del, init_z, max_z, min_z)

if plot_del
    init_z = 0;
end

del = max([abs(max_z-init_z), abs(init_z-min_z)]);
if del == 0
    del = 1;
end

climits = [floor(init_z-del) ceil(init_z+del)];

clim(ax, climits)

c = colorbar(ax);

if climits(1) < 0 && ~plot_del
    c.Limits = [0 climits(2)];
else
    c.Limits = climits;
end


end

function makeColorbarForAll(ax_cell, plot_del, init_z, max_z, min_z)

if plot_del
    max_del = ceil(max([abs(max_z), abs(min_z)], [], "all" ));
    climits = [-max_del max_del];
else
    climits = [0 ceil(max(max_z, [], "all"))];
end

for a = 1:numel(ax_cell)
    for p = 1:numel(ax_cell{a})
        ax = ax_cell{a}(p);

        clim(ax,  climits)
    end
end

c = colorbar;
c.Layout.Tile = "east";

end
