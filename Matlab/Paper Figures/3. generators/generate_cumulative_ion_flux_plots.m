function [T_main, ax] = generate_cumulative_ion_flux_plots(data)

figure(1)
clf

T_main = tiledlayout(2,1);

Trow1 = tiledlayout(T_main, 1,3);
Trow1.Layout.Tile = 1;
title(Trow1, "Cumulative Potassium Ion Influx to Center Compartment by Transport Mechanism")

Trow2 = tiledlayout(T_main, 1,3);
Trow2.Layout.Tile = 2;
title(Trow2, "Net Cumulative Potassium Ion Influx to Center Compartment")

lw = 2;

M = length(data.incl_idx);

for m = 1:(M-1)
    ax(m) = nexttile(Trow1);
    hold on
    plot(data.t{m}(1:10:end), data.Im_delNk{m}(1:10:end), 'LineWidth',lw, 'Color',data.colors.m);
    sumIi = data.Ii_delNk{m}(1:10:end,1)+data.Ii_delNk{m}(1:10:end,2);
    plot(data.t{m}(1:10:end), sumIi(:), 'LineWidth',lw, 'Color',data.colors.i);
    if ~isempty(data.Ji_delNk{m})
        sumJi = data.Ji_delNk{m}(1:10:end,1)+data.Ji_delNk{m}(1:10:end,2);
    else
        sumJi = zeros(size(sumIi));
    end
    plot(data.t{m}(1:10:end), sumJi(:), '--', 'LineWidth',lw, 'Color', data.colors.i)
    hold off
    title(data.titles(m))
    xlabel('Time (s)')
    ylabel('\Delta K+ (fmol)',"FontWeight","Bold")
    grid on

    

    ax(M+m) = nexttile(Trow2);
    hold on
    plot(data.t{m}(1:10:end), data.Ki_delNk{m}(1:10:end), 'LineWidth',lw, 'Color', 'k')
    plot(data.t{m}(1:10:end), data.Im_delNk{m}(1:10:end)+sumIi+sumJi(:),':', 'LineWidth',lw, 'Color','r')
    plot(data.t{m}(1:10:end), data.Im_delNk{m}(1:10:end)+sumJi(:),'--','LineWidth',lw, 'Color','r')
    xlabel('Time (s)')
    ylabel('\Delta K+ (fmol)',"FontWeight","Bold")
    grid on
end
m = M;
ax(m) = nexttile(Trow1);
hold on
plot(data.t{m}(1:10:end), data.Im_delNk{m}(1:10:end), 'LineWidth',lw, 'Color',data.colors.m);
sumIi = data.Ii_delNk{m}(1:10:end,1)+data.Ii_delNk{m}(1:10:end,2);
plot(data.t{m}(1:10:end), sumIi(:), 'LineWidth',lw, 'Color',data.colors.i);
hold off
title(data.titles(m))
xlabel('Time (s)')
ylabel('\Delta K+ (fmol)',"FontWeight","Bold")
grid on



ax(M+m) = nexttile(Trow2);
hold on
plot(data.t{m}(1:10:end), data.Ki_delNk{m}(1:10:end), 'LineWidth',lw, 'Color', 'k')
plot(data.t{m}(1:10:end), data.Im_delNk{m}(1:10:end)+sumIi,':', 'LineWidth',lw, 'Color','r')
xlabel('Time (s)')
ylabel('\Delta K+ (fmol)',"FontWeight","Bold")
grid on

h1 = flipud(get(ax(2), 'Children'));

lgd1 = legend(h1, {"Im", "Ii *", "Ji"});
title(lgd1, "Transport Mechanism")
lgd1.Layout.Tile = "east";

h2 = flipud(get(ax(M+2), 'Children'));

lgd2 = legend(h2, {"\Deltac_i", "Im + Ii + Ji **", "Im + Ji"});
title(lgd2, 'Calculation for Net Influx')
lgd2.Layout.Tile = "east";

linkaxes(ax)


end