function out = getCppMiddleCompartmentData(data)

% fibers = [ "c"];

F = 96.485;
voli = 39.269908169872416;

% time
t = data.c.t;
dt = t(2)-t(1);

f = "c";
%% simplify structs
d = data.(f);

%% middle compartment indexing
rec_mid = 3;

% % [prev mid next]
% L = c.L((mid_idx):(mid_idx+1)); % um
% Ai = c.Ai((mid_idx):(mid_idx+1)); % um^2


% %% time-variant variables
% % [prev mid next]
v = d.V(:, [rec_mid, rec_mid-1]); % mV
% % 
vext = 0.3 ./ (4*pi*sqrt([0 50].^2 + 500^2)) * 500 * 1e3; % mV
% 
vi = d.Vi(:, [rec_mid, rec_mid-1]);
% 
out.(f).v = v;
out.(f).vext = vext;
% % out.(f).eext = d.e_extracellular.value(:,find(d.e_extracellular.comp_id == mid_id,1));
out.(f).vi = vi;
% 
% % [prev mid]
dvi = vi(:,1) - vi(:,2); % (k-1) - (k); % mV
% 
out.(f).dvi = dvi;

% [mid next]
ki = d.ki(:,  [rec_mid, rec_mid-1]); % mM

out.(f).ki = ki;

% [mid]
dki = ki(:,1) - ki(:,2);

out.(f).dki = dki;

% [ mid next]
nai = d.nai(:, [rec_mid, rec_mid-1]); % mM

out.(f).nai = nai;

% [mid]
dnai = nai(:,1) - nai(:,2);

out.(f).dnai = dnai;

% [prev mid next]
% ci = ki+nai;
% 
% kfrac = ki ./ ci;
% 
% nafrac = nai ./ ci;
% 
% % [prev mid]
% Ri = rho .* ((L(1)/2 ./ Ai(1)) + (L(2)/2 ./ Ai(2))) * 1e4; % R = p x (L/A)
% % Rtot is half compartments in series.
% % (Ohm x cm x um)/(um^2) x 1e4 um/cm -> Ohm
% 
% Rk = rho .* ((L(1)'/2 ./ Ai(1)').*kfrac(:,1) + (L(2)'/2 ./ Ai(2)').*kfrac(:,2)) * 1e4;
% Rna = rho .* ((L(1)'/2 ./ Ai(1)').*nafrac(:,1) + (L(2)'/2 ./ Ai(2)').*nafrac(:,2)) * 1e4;

% [prev mid]
% out.(f).Ii.I = dvi ./ Ri' * 1e6; % mV / Ohm = mA; mA * 1e6 nA/mA -> nA

out.(f).Ii.Ik = d.IiK(:,rec_mid) * 1e3;
out.(f).Ii.Ina = d.IiNa(:,rec_mid) * 1e3;
out.(f).Ii.I = out.(f).Ii.Ik + out.(f).Ii.Ina;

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

out.(f).Im.Ik = d.ImK(:,rec_mid) * 1e3;
out.(f).Im.Ina = d.ImNa(:,rec_mid) * 1e3;
out.(f).Im.I = out.(f).Im.Ik + out.(f).Im.Ina;

[Ndot, delN, delc] = performOutputCalculationsI(t, out.(f).Im.I, F, voli);
out.(f).Im.Ndot = Ndot;
out.(f).Im.delN = delN;
out.(f).Im.delc = delc;

[Ndot, delN, delc] = performOutputCalculationsI(t, out.(f).Im.Ik, F, voli);
out.(f).Im.Ndotk = Ndot;
out.(f).Im.delNk = delN;
out.(f).Im.delck = delc;

[Ndot, delN, delc] = performOutputCalculationsI(t, out.(f).Im.Ina, F, voli);
out.(f).Im.Ndotna = Ndot;
out.(f).Im.delNna = delN;
out.(f).Im.delcna = delc;



end


function [Ndot, delN, delc] = performOutputCalculationsI(t, I, F, vol)

Ndot = -I / F; % nA / (C/mmol) = 1e-9 C/s x 1e-3 s/ms x mmol/C x 1e12 fmol/mmol -> fmol/ms

delN = cumtrapz(t, Ndot); % fmol

delc = delN ./ vol * 1e3; % fmol / um^3 x (1e4 um / cm)^3 x (1e-9 mmol / fmol) -> mM

end

function [I, delN, delc] = performOutputCalculationsNdot(t, Ndot, F, vol)

I = -Ndot * F; % fmol/ms * (C/mmol) x 1e3 ms/s x 1e-12 mmol/fmol -> nA

delN = cumtrapz(t, Ndot); % fmol

delc = delN ./ vol * 1e3; % fmol / um^3 x (1e4 um / cm)^3 x (1e-12 mmol / fmol) -> mM

end