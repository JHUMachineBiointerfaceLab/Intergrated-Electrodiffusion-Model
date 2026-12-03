function PlotDemo(input_path, output_path)

mfilePath = mfilename('fullpath');
if contains(mfilePath, 'LiveEditorEvaluationHelper')
    mfilePath = matlab.desktop.editor.getActiveFilename;
end
currentPath = fileparts(mfilePath);

addpath(fullfile(currentPath, "../Matlab/utils/ours"));

if ~exist(output_path, "dir")
    mkdir(output_path);
end

our_exp = LoadOurExp(input_path, "Vm");
t = LoadOurVar("/t", our_exp.path, "Vm");
V = LoadOurVar("/V", our_exp.path, "Vm");

f = figure("Name", our_exp.exp.config.name);
plot(t, V);
grid on
if our_exp.exp.fiber.type == "A"
    region_labels = ["IN", "JP", "PN", "NR"]';
    legend(compose("Comp. #%03d (%s)", our_exp.cids, region_labels(our_exp.pat+1)))
else
    legend(compose("Comp. #%03d", our_exp.cids))
end
title(our_exp.exp.config.name)
ylabel("Voltage (mV)")
xlabel("Time (msec)")

exportgraphics(f, fullfile(output_path, f.Name + ".png"), "Resolution", 600);
