function [geom, neuron, ours] = getCompartments()

% C-Fiber
geom.c.d = 1;       % Fiber diameter (um)
geom.c.w = 50;      % Compartment width (um)

% A-Fiber
geom.node.d = 3.3;  % Intra-axonal diameter of the NR region
geom.node.w = 1;    % Compartment width (um)
geom.node.count = 1;% Number of NR regions per repeat
geom.node.sp = 1.9;
geom.mas.d = 3.3;
geom.mas.w = 3;
geom.mas.count = 2;
geom.mas.sp = 0.0025;
geom.ps.d = 6.9;
geom.ps.w = 46;
geom.ps.count = 2;
geom.ps.sp = 0.008;
geom.ins.d = 6.9;
geom.ins.count = 6;
geom.ins.sp = 0.008;

geom.dx = 1150;     % Length of each repeating segment
geom.ins.w = (geom.dx - geom.node.count * geom.node.w - geom.mas.count * geom.mas.w - geom.ps.count * geom.ps.w) / geom.ins.count;

geom.Nn = 21;       % Number of repeats

neuron.axonrep = ["node", "mas", "ps", repmat("ins", 1, geom.ins.count), "ps", "mas"];
neuron.axonpat = [repmat(neuron.axonrep, 1, geom.Nn-1), "node"];

ours.axonrep = [repmat("ins", 1, geom.ins.count/2), "ps", "mas", "node", "mas", "ps", repmat("ins", 1, geom.ins.count/2)];
ours.axonpat = repmat(ours.axonrep, 1, geom.Nn);

neuron.a.Nc = numel(neuron.axonpat);    % total number of compartments
ours.a.Nc = numel(ours.axonpat);        % total number of compartments

% A-Fiber Geometry
neuron.a.w = zeros(1, neuron.a.Nc);     % Compartment Width (um)
neuron.a.d = zeros(1, neuron.a.Nc);     % Intr-axonal diameter (um)
neuron.a.x0 = zeros(1, neuron.a.Nc);    % Start of compartment
neuron.a.xC = zeros(1, neuron.a.Nc);    % Middle of compartment
neuron.a.x1 = zeros(1, neuron.a.Nc);    % End of compartment
neuron.a.sec_id = zeros(1, neuron.a.Nc); % Index of this compartment type

neuron.a.sp = zeros(1, neuron.a.Nc);

neuron.a.node_idx = [];
neuron.a.mas_idx = [];
neuron.a.ps_idx = [];
neuron.a.ins_idx = [];

for i = 1:neuron.a.Nc
    if neuron.axonpat(i) == "node"
        neuron.a.d(i) = geom.node.d;
        neuron.a.w(i) = geom.node.w;
        neuron.a.node_idx = [neuron.a.node_idx i];
        neuron.a.sec_id(i) = length(neuron.a.node_idx)-1;
        neuron.a.sp(i) = geom.node.sp;
    elseif neuron.axonpat(i) == "mas"
        neuron.a.d(i) = geom.mas.d;
        neuron.a.w(i) = geom.mas.w;
        neuron.a.mas_idx = [neuron.a.mas_idx i];
        neuron.a.sec_id(i) = length(neuron.a.mas_idx)-1;
        neuron.a.sp(i) = geom.mas.sp;
    elseif neuron.axonpat(i) == "ps"
        neuron.a.d(i) = geom.ps.d;
        neuron.a.w(i) = geom.ps.w;
        neuron.a.ps_idx = [neuron.a.ps_idx i];
        neuron.a.sec_id(i) = length(neuron.a.ps_idx)-1;
        neuron.a.sp(i) = geom.ps.sp;
    elseif neuron.axonpat(i) == "ins"
        neuron.a.d(i) = geom.ins.d;
        neuron.a.w(i) = geom.ins.w;
        neuron.a.ins_idx = [neuron.a.ins_idx i];
        neuron.a.sec_id(i) = length(neuron.a.ins_idx)-1;
        neuron.a.sp(i) = geom.ins.sp;
    end

    if i > 1
        neuron.a.x0(i) = neuron.a.x1(i-1);
    end

    neuron.a.x1(i) = neuron.a.x0(i)+neuron.a.w(i);
    neuron.a.xC(i) = mean([neuron.a.x0(i) neuron.a.x1(i)]);
end

neuron.a.L = neuron.a.x1(end);
neuron.a.Ai = pi * (neuron.a.d/2).^2;
neuron.a.Vi = neuron.a.w .* neuron.a.Ai;
neuron.a.Am = pi * neuron.a.d .* neuron.a.w;
neuron.a.Ap = pi * (neuron.a.d .* neuron.a.sp + neuron.a.sp.^2);
neuron.a.Vp = neuron.a.w .* neuron.a.Ap;
neuron.a.Ab = pi * (neuron.a.d + 2*neuron.a.sp) .* neuron.a.w;

neuron.c.x1 = geom.c.w:geom.c.w:neuron.a.L;
neuron.c.x0 = neuron.c.x1-geom.c.w;
neuron.c.xC = neuron.c.x1-geom.c.w/2;

neuron.c.Nc = length(neuron.c.x1);

neuron.c.sp = 14.5e-3;
neuron.c.Ai = repmat(pi * (geom.c.d/2)^2, 1, neuron.c.Nc);
neuron.c.Vi = geom.c.w .* neuron.c.Ai;
neuron.c.Am = repmat(pi * geom.c.d * geom.c.w, 1, neuron.c.Nc);
neuron.c.Ap = repmat(pi * (geom.c.d * neuron.c.sp + neuron.c.sp^2), 1, neuron.c.Nc);
neuron.c.Vp = geom.c.w .* neuron.c.Ap;
neuron.c.Ab = repmat(pi * (geom.c.d + 2*neuron.c.sp) * geom.c.w, 1, neuron.c.Nc);


ours.a.w = zeros(1, ours.a.Nc);
ours.a.d = zeros(1, ours.a.Nc);
ours.a.x0 = zeros(1, ours.a.Nc);
ours.a.xC = zeros(1, ours.a.Nc);
ours.a.x1 = zeros(1, ours.a.Nc);
ours.a.sec_id = zeros(1, ours.a.Nc);
ours.a.sp = zeros(1, ours.a.Nc);

ours.a.node_idx = [];
ours.a.mas_idx = [];
ours.a.ps_idx = [];
ours.a.ins_idx = [];

for i = 1:ours.a.Nc
    if ours.axonpat(i) == "node"
        ours.a.d(i) = geom.node.d;
        ours.a.w(i) = geom.node.w;
        ours.a.node_idx = [ours.a.node_idx i];
        ours.sec_id(i) = length(ours.a.node_idx) - 1;
        ours.a.sp(i) = geom.node.sp;
    elseif ours.axonpat(i) == "mas"
        ours.a.d(i) = geom.mas.d;
        ours.a.w(i) = geom.mas.w;
        ours.a.mas_idx = [ours.a.mas_idx i];
        ours.sec_id(i) = length(ours.a.mas_idx) - 1;
        ours.a.sp(i) = geom.mas.sp;
    elseif ours.axonpat(i) == "ps"
        ours.a.d(i) = geom.ps.d;
        ours.a.w(i) = geom.ps.w;
        ours.a.ps_idx = [ours.a.ps_idx i];
        ours.sec_id(i) = length(ours.a.ps_idx) - 1;
        ours.a.sp(i) = geom.ps.sp;
    elseif ours.axonpat(i) == "ins"
        ours.a.d(i) = geom.ins.d;
        ours.a.w(i) = geom.ins.w;
        ours.a.ins_idx = [ours.a.ins_idx i];
        ours.sec_id(i) = length(ours.a.ins_idx) - 1;
        ours.a.sp(i) = geom.ins.sp;
    end

    if i > 1
        ours.a.x0(i) = ours.a.x1(i-1);
    end

    ours.a.x1(i) = ours.a.x0(i)+ours.a.w(i);
    ours.a.xC(i) = mean([ours.a.x0(i) ours.a.x1(i)]);
end

ours.a.L = ours.a.x1(end);
ours.a.Ai = pi * (ours.a.d/2).^2;
ours.a.Vi = ours.a.w .* ours.a.Ai;
ours.a.Am = pi * ours.a.d .* ours.a.w;
ours.a.Ap = pi * (ours.a.d .* ours.a.sp + ours.a.sp.^2);
ours.a.Vp = ours.a.w .* ours.a.Ap;
ours.a.Ab = pi * (ours.a.d + 2*ours.a.sp) .* ours.a.w;

ours.c.x1 = geom.c.w:geom.c.w:ours.a.L;
ours.c.x0 = ours.c.x1-geom.c.w;
ours.c.xC = ours.c.x1-geom.c.w/2;

ours.c.Nc = length(ours.c.x1);

ours.c.sp = 14.5e-3;
ours.c.L = ours.c.x1(end);
ours.c.Ai = repmat(pi * (geom.c.d/2).^2, 1, ours.c.Nc);
ours.c.Vi = geom.c.w .* ours.c.Ai;
ours.c.Am = repmat(pi * geom.c.d .* geom.c.w, 1, ours.c.Nc);
ours.c.Ap = repmat(pi * (geom.c.d .* ours.c.sp + ours.c.sp.^2), 1, ours.c.Nc);
ours.c.Vp = geom.c.w .* ours.c.Ap;
ours.c.Ab = repmat(pi * (geom.c.d + 2*ours.c.sp) .* geom.c.w, 1, ours.c.Nc);

geom.rec.node_ids = [1 10 11 19];


node_comp_idx = neuron.a.node_idx(geom.rec.node_ids + 1);
nonnode_comp_idx = node_comp_idx(2):node_comp_idx(3);
neuron.a.rec.comp_idx = unique([node_comp_idx nonnode_comp_idx]);
neuron.a.rec.xC = neuron.a.xC(neuron.a.rec.comp_idx);

neuron.c.rec.comp_idx = zeros(1, length(neuron.a.rec.comp_idx));
for i = 1:length(neuron.a.rec.comp_idx)
    delta = abs(neuron.a.rec.xC(i) - neuron.c.xC);
    neuron.c.rec.comp_idx(i) = find(delta == min(delta), 1);
end
neuron.c.rec.comp_idx = unique(neuron.c.rec.comp_idx);
neuron.c.rec.xC = neuron.c.xC(neuron.c.rec.comp_idx);

neuron.a.rec.comp_id = neuron.a.rec.comp_idx-1;
neuron.c.rec.comp_id = neuron.c.rec.comp_idx-1;

node_comp_idx = ours.a.node_idx(geom.rec.node_ids + 1);
nonnode_comp_idx = node_comp_idx(2):node_comp_idx(3);
ours.a.rec.comp_idx = unique([node_comp_idx nonnode_comp_idx]);
ours.a.rec.xC = ours.a.xC(ours.a.rec.comp_idx);

ours.c.rec.comp_idx = zeros(1, length(ours.a.rec.comp_idx));
for i = 1:length(ours.a.rec.comp_idx)
    delta = abs(ours.a.rec.xC(i) - ours.c.xC);
    ours.c.rec.comp_idx(i) = find(delta == min(delta), 1);
end
ours.c.rec.comp_idx = unique(ours.c.rec.comp_idx);
ours.c.rec.xC = ours.c.xC(ours.c.rec.comp_idx);

ours.a.rec.comp_id = ours.a.rec.comp_idx-1;
ours.c.rec.comp_id = ours.c.rec.comp_idx-1;

geom.offset.a.Nc = ours.a.rec.comp_id(1) - neuron.a.rec.comp_id(1);
geom.offset.a.x = ours.a.x1(geom.offset.a.Nc);







