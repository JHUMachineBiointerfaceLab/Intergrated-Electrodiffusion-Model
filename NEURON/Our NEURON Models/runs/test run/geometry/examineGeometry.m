a = readtable("bellinger_a_geometry.csv");

a_L = a.x1_um(end);
a_mid_comp_idx = find(a.mid_xc_um == 0);

c = readtable("tigerholm_c_geometry.csv");

c_L = c.x1_um(end);
c_mid_comp_idx = find(c.mid_xc_um == 0);

figure
plot(a.mid_xc_um, ones(size(a.mid_xc_um)), 'b.', 'MarkerSize',15)
hold on
plot(a.mid_x1_um, ones(size(a.mid_x1_um)), 'b|', 'MarkerSize',10, 'LineWidth',2)
plot(c.mid_xc_um, zeros(size(c.mid_xc_um)),'k.', 'MarkerSize',15)
plot(c.mid_x1_um, zeros(size(c.mid_x1_um)), 'k|', 'MarkerSize',10, 'LineWidth',2)
hold off

grid on
ylim([-1 2])

%%

node_comp_ids = zeros(21, 2);

sec = "node";

for i = 1:21
    secid = i-1;

    node_comp_ids(i,:) = find_c_overlap(sec, secid, a, c);
end

%%

function comp_ids = find_c_overlap(sec, secid, a, c)
a_comp_idx = find(a.section_type == sec & a.section_type_id == secid);

a_x = a.mid_xc_um(a_comp_idx);
c_xc = c.mid_xc_um;

xdiff = abs(a_x - c_xc);

[~,c_comp_idx] = min(xdiff);

comp_ids = [a_comp_idx-1 c_comp_idx-1];




end