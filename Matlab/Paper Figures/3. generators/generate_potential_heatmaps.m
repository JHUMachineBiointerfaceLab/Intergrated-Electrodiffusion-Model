function [T_main, ax_cell] = generate_potential_heatmaps(data)

tmax = 0;
for i = 1:numel(data.t)
    tmax = max([tmax max(data.t{i})]);
end

figure(1)
clf

T_main = tiledlayout(4, 1, "TileIndexing","columnmajor");

T_VwrtGND = tiledlayout(T_main, 3, 3, "TileIndexing","columnmajor");
T_VwrtGND.Layout.Tile = 1;
T_VwrtGND.Layout.TileSpan = [3 1];
T_Vm = tiledlayout(T_main, 1, 3);
T_Vm.Layout.Tile = 4;

max_z = zeros(4,3);
min_z = zeros(4,3);

i = 1;
j = 1;

for m = 1:length(data.incl_idx)

    x = data.cid{m};
    y = data.t{m};
    
    VwrtGND_ax((j-1)*3+i) = nexttile(T_VwrtGND);
    z = data.Ve{m};
    makeSurfPlot(gca, x, y, z, tmax)
    title("V_e")
    max_z(i,j) = max(z, [], "all");
    min_z(i,j) = min(z, [], "all");
    
    i = i+1;
    VwrtGND_ax((j-1)*3+i) = nexttile(T_VwrtGND);
    z = data.Vp{m};
    makeSurfPlot(gca, x, y, z,tmax)
    title("V_p")
    max_z(i,j) = max(z, [], "all");
    min_z(i,j) = min(z, [], "all");

    i = i+1;
    VwrtGND_ax((j-1)*3+i) = nexttile(T_VwrtGND);
    z = data.Vi{m};
    makeSurfPlot(gca, x, y, z, tmax)
    title("V_i")

    max_z(i,j) = max(z, [], "all");
    min_z(i,j) = min(z, [], "all");
    
    i = i+1;
    Vm_ax(j) = nexttile(T_Vm);
    z = data.Vm{m};
    makeSurfPlot(gca, x, y, z,tmax)
    title("V_m = V_i - V_p")
   
    max_z(i,j) = max(z, [], "all");
    min_z(i,j) = min(z, [], "all");
 
    i = 1;
    j = j+1;
end

% Color Limits and Color Bars
ax_cell = {VwrtGND_ax, Vm_ax};
rows = {1:3, 4};


makeColorbarsPerRow(ax_cell, rows, max_z, min_z)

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

function makeColorbarsPerRow(ax_cell, rows, max_z, min_z)
negonly = [0,1];
for i = 1:numel(ax_cell)
    setCLimAndMakeRowColorbar(ax_cell{i}, max_z(rows{i},:), min_z(rows{i},:), negonly(i));
end
end

function setCLimAndMakeRowColorbar(ax, max_z, min_z, negonly)


del = max([abs(max_z), abs(min_z)], [],"all");
if del == 0
    del = 1;
end

del = 100;

del = ceil(del/50)*50; 
climits = [-del del];
if negonly
    climits(2) = 50;
end

for a = 1:numel(ax)
    clim(ax(a), climits)
end

c = colorbar(ax(2));
c.Layout.Tile = 'east';

end


