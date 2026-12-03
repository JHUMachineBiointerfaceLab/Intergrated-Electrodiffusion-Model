function generate_ads_plots(data)



fibers = ["a","c"];

figure(1)
clf

M = 3;
base_colors = [255 160  16;
                 0  192   0;
               160   32 255] / 256;
light_colors = [254 183  75;
                 16 254  16;
                183 87 255] / 256;   
dark_colors = [203 122   0;
                 0 144   0;
               123   0 215] / 256;

N_plot_types = 5;
N_fibers = numel(fibers);
T_main = tiledlayout(N_plot_types,N_fibers, "TileIndexing", "columnmajor");
% T_left = tiledlayout(T_main, 2,2);
% T_left.Layout.Tile = 1;
% T_left.Layout.TileSpan = [1 2];
% 
% T_right = tiledlayout(T_main, 3,1);
% T_right.Layout.Tile = 3;

tile = 0;
for fiber = fibers
    if fiber == "a"
        xlimits = [-1 15];
        ylimits = [-100 80];
    elseif fiber == "c"
        xlimits = [-1 60];
        ylimits = [-100 80];
    end
    for m = 1:M
        % First Pulse
        p = 1;
        [t, Vm_A, Vm_B] = get_window_data(data.(fiber).windows, m, p);
        
        t = t-2;
        nexttile(tile+1)
        stim = zeros(size(t));
        stim(t >= 0 & t <= 0.5) = 1;
        stim(t > 0.5 & t < 10.5) = -1/20;

        if fiber == "a"
            amp = 1;
        elseif fiber == "c"
            amp = 5;
        end
        stim = stim*amp;

        plot(t, stim, 'k')
        xlim(xlimits)
        ylim([-1 6])
        
        ax(m) = nexttile(tile+m+1);
        hold on
        plot(t, Vm_A, 'color', light_colors(m,:), "LineStyle",'--')
        plot(t, Vm_B, 'color', light_colors(m,:), "LineStyle",'-')
        hold off
        xlabel("Time (ms)")
        ylabel("Membrane Potential (mV)")

        % Last Pulse
        p = data.window.N;
        [t, Vm_A, Vm_B] = get_window_data(data.(fiber).windows, m, p);
        t = t-2;
        hold on
        plot(t, Vm_A, 'color', dark_colors(m,:), "LineStyle",'--')
        plot(t, Vm_B, 'color', dark_colors(m,:), "LineStyle",'-')
        hold off
        xlabel("Time (ms)")
        ylabel("Membrane Potential (mV)")

        

        % dt
        dt = data.(fiber).dt{m};

        nexttile(tile+M+2)
        hold on
        plot(1:data.window.N, dt, 'color', base_colors(m,:))
        hold off
        xlabel("Pulse Number")
        ylabel("Latency (ms)")

    end
    linkaxes(ax)
    axes(ax(1))
    clearvars ax
    xlim(xlimits)
    ylim(ylimits)
    tile = tile+N_plot_types;
end

end


function [t, Vm_A, Vm_B] = get_window_data(windows, model, pulse)

t = windows{model, pulse}(:,1);
Vm_A = windows{model, pulse}(:,2);
Vm_B = windows{model, pulse}(:,3);

end


