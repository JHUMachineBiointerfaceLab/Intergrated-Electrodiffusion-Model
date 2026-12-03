function [config] = LoadOurExp(root, name)

    config = struct();

    config.path = root;
    config.exp = jsondecode(fileread(fullfile(root, 'exp.json')));
    config.geom = jsondecode(fileread(fullfile(root, 'output', 'axonpat.json')));

    comps = config.exp.loggers.(name).compartments;
    if isa(comps, "string")
        if comps == "all"
            config.cids = 1:length(config.geom.fiber.axonpat);
        else
            error("Unkown compartments type!")
        end
    elseif isa(comps, "double")
        config.cids = 1 + comps;
    end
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