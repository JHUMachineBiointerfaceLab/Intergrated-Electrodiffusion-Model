reload = 1;

clearvars -except reload info

addpath(genpath("0. helpers\"))
addpath(genpath("1. getters\"))
addpath(genpath("2. loaders\"))
addpath(genpath("3. generators\"))
addpath(genpath("4. preparers\"))


if ~exist("info", "var") || ~exist("constants", "var") || reload
    selected_nrn_run = "laptop_data_collection";
    
    base_dir = "C:\Users\grace\OneDrive - Johns Hopkins\" + ...
        "Machine Biointerface Lab - Axon Computational Model Teams\" + ...
        "Data\Comparison Data\";
    
    [info, constants] = get_standardized_info(base_dir, selected_nrn_run);
end

%% COMP VS XC PLOTS
generate_comp_vs_xC_plot(info)

%% FIBER AND SIM SELECTION

fiber = "a";
% fiber = "c";

% sim = "ads";
sim = "dc";



%% POTENTIAL COMPARISONS (FULL AXON, CHECKPOINT DATA)
prepare_potential_heatmaps_for_fiber_and_sim(info, fiber, sim)

%% CONCENTRATION COMPARISONS (FULL AXON, CHECKPOINT DATA)
prepare_concentration_heatmaps_for_fiber_and_sim(info, fiber, sim)

%% CONCENTRATION AND POTENTIAL COMPARISONS (FULL AXON, CHECKPOINT DATA)
prepare_concentration_and_potential_heatmaps_for_fiber_and_sim(info, fiber, sim)

%% POTASSIUM INFLUX COMPARISONS (MIDDLE COMPARTMENT, TIME-SERIES DATA)
prepare_cumulative_ion_flux_plots_for_fiber_and_sim(info, constants, fiber, sim)



%% ADS PLOTS
prepare_ads_plots(info)


