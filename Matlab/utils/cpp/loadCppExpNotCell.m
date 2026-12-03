function [config] = loadCppExpNotCell(root)

    config = struct();

    config.path = root;
    config.exp = jsondecode(fileread(fullfile(root, 'exp.json')));
    config.cids = 1 + config.exp.loggers.compartments;
    config.geom = jsondecode(fileread(fullfile(root, 'output', 'axonpat.json')));
    config.pat = config.geom.fiber.axonpat(config.cids);
    config.xc = config.geom.fiber.xC(config.cids);

    if config.exp.fiber.type == "A"
        [~, nr_idxs, ~] = intersect(find(config.geom.fiber.axonpat == 3), config.cids);
        config.selector = config.pat == 3;
        config.labels = compose("NR #%02d", nr_idxs);
    else
        config.selector = true(size(config.pat));
        config.labels = compose("CC #%03d", config.cids);
    end

end