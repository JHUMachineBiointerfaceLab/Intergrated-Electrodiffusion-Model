function out = getNrnMiddleCompDataTimeSeries(data, comps, modelType)

% fibers = [ "c"];

% time
t = data.t;
dt = t(2)-t(1);

% constants
F = comps.constants.Fara;

f = "c";
%% simplify structs
d = data.(f);
c = comps.(f);

%% middle compartment indexing
mid_idx = c.scalars.center_comp_idx;
mid_id = mid_idx-1;

rec_mid = find(d.rec_idxs == mid_idx-1);

%% time-invariant parameters
rho = c.scalars.rhoi; % Ohm x cm
Dk = c.scalars.Dk;
Dna = c.scalars.Dna;

voli = c.voli(mid_idx); % um^3

% [prev mid next]
L = c.L((mid_idx):(mid_idx+1)); % um
Ai = c.Ai((mid_idx):(mid_idx+1)); % um^2


%% time-variant variables
% [prev mid next]
v = d.Vm_mV(:, (rec_mid):(rec_mid+1)); % mV

vext = 0.3 ./ (4*pi*sqrt([0 50].^2 + 500^2)) * 500 * 1e3; % mV

vi = v+vext;

out.(f).v = v;
out.(f).vext = vext;
% out.(f).eext = d.e_extracellular.value(:,find(d.e_extracellular.comp_id == mid_id,1));
out.(f).vi = vi;

% [prev mid]
dvi = vi(:,1) - vi(:,2); % (k-1) - (k); % mV

out.(f).dvi = dvi;

% [mid next]
ki = d.ki_mM(:, (rec_mid):(rec_mid+1)); % mM

out.(f).ki = ki;

% [mid]
dki = ki(:,1) - ki(:,2);

out.(f).dki = dki;

% [ mid next]
nai = d.nai_mM(:, (rec_mid):(rec_mid+1)); % mM

out.(f).nai = nai;

% [mid]
dnai = nai(:,1) - nai(:,2);

out.(f).dnai = dnai;

% [prev mid next]
ci = ki+nai;

kfrac = ki ./ ci;

nafrac = nai ./ ci;

% [prev mid]
Ri = rho .* ((L(1)/2 ./ Ai(1)) + (L(2)/2 ./ Ai(2))) * 1e4; % R = p x (L/A)
% Rtot is half compartments in series.
% (Ohm x cm x um)/(um^2) x 1e4 um/cm -> Ohm

Rk = rho .* ((L(1)'/2 ./ Ai(1)').*kfrac(:,1) + (L(2)'/2 ./ Ai(2)').*kfrac(:,2)) * 1e4;
Rna = rho .* ((L(1)'/2 ./ Ai(1)').*nafrac(:,1) + (L(2)'/2 ./ Ai(2)').*nafrac(:,2)) * 1e4;

% [prev mid]
out.(f).Ii.I = dvi ./ Ri' * 1e6; % mV / Ohm = mA; mA * 1e6 nA/mA -> nA

out.(f).Ii.Ik = dvi ./ Rk * 1e6;
out.(f).Ii.Ina = dvi ./ Rna * 1e6;

% [prev mid]
[Ndot, delN, delc] = performOutputCalculationsI(t, out.(f).Ii.I, F, voli);
out.(f).Ii.Ndot = Ndot;
out.(f).Ii.delN = delN;
out.(f).Ii.delc = delc;

[Ndot, delN, delc] = performOutputCalculationsI(t, out.(f).Ii.Ik, F, voli);
out.(f).Ii.Ndotk = Ndot;
out.(f).Ii.delNk = delN;
out.(f).Ii.delck = delc;

[Ndot, delN, delc] = performOutputCalculationsI(t, out.(f).Ii.Ina, F, voli);
out.(f).Ii.Ndotna = Ndot;
out.(f).Ii.delNna = delN;
out.(f).Ii.delcna = delc;

if modelType == "Original Neuron Model"
    out.(f).Ji.Ndotk = zeros(length(t), 2);

    out.(f).Ji.Ndotna = zeros(length(t), 2);

elseif modelType == "Modified Neuron Model"
    GDk = Dk ./ ((L(1)/2 ./ Ai(1)) + (L(2)/2 ./ Ai(2))); % um/ms / um/um^3 -> um^3/ms

    out.(f).Ji.Ndotk = -GDk' .* dki * 1e-3; % um^3/ms x 1e-3 mmol/cm^3 x (1e-4 cm / um)^3 x 1e12 fmol/mmol -> fmol/ms

    GDna = Dna ./ ((L(1)/2 ./ Ai(1)) + (L(2)/2 ./ Ai(2))); % um/ms / um/um^3 -> um^3/ms

    out.(f).Ji.Ndotna = -GDna' .* dnai * 1e-3; % um^3/ms x 1e-3 mmol/cm^3 x (1e-4 cm / um)^3 x 1e12 fmol/mmol -> fmol/ms

end

[I, delN, delc] = performOutputCalculationsNdotJ(t, out.(f).Ji.Ndotk, F, voli);
out.(f).Ji.Ik = I;
out.(f).Ji.delNk = delN;
out.(f).Ji.delck = delc;

[I, delN, delc] = performOutputCalculationsNdotJ(t, out.(f).Ji.Ndotna, F, voli);
out.(f).Ji.Ina = I;
out.(f).Ji.delNna = delN;
out.(f).Ji.delcna = delc;

out.(f).Ji.I = out.(f).Ji.Ik + out.(f).Ji.Ina;
out.(f).Ji.Ndot = out.(f).Ji.Ndotk + out.(f).Ji.Ndotk;
out.(f).Ji.delN = out.(f).Ji.delNk + out.(f).Ji.delNna;
out.(f).Ji.delc = out.(f).Ji.delck + out.(f).Ji.delcna;



end


function [Ndot, delN, delc] = performOutputCalculationsI(t, I, F, vol)

Ndot = -I / F; % nA / (C/mmol) = 1e-9 C/s x 1e-3 s/ms x mmol/C x 1e12 fmol/mmol -> fmol/ms

delN = cumtrapz(t, Ndot); % fmol

delc = delN ./ vol * 1e3; % fmol / um^3 x (1e4 um / cm)^3 x (1e-9 mmol / fmol) -> mM

end

function [I, delN, delc] = performOutputCalculationsNdotJ(t, Ndot, F, vol)

I = -Ndot * F; % fmol/ms * (C/mmol) x 1e3 ms/s x 1e-12 mmol/fmol -> nA

delN = cumtrapz(t, Ndot); % fmol

delc = delN ./ vol * 1e3; % fmol / um^3 x (1e4 um / cm)^3 x (1e-12 mmol / fmol) -> mM

end