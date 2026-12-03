
#include <eigen3/Eigen/SparseCore>
#include <eigen3/unsupported/Eigen/IterativeSolvers>
#include <random>
#include <spdlog/spdlog.h>

#include "definitions.h"

#include "Config.h"
#include "modelEqns.h"

void BuildAFiber(allParameters& params, const Config::ExperimentV1& exp, const Config::AFiberConfig& aFiber);
void BuildCFiber(allParameters& params, const Config::ExperimentV1& exp, const Config::CFiberConfig& cFiber);

allParameters defineModelParameters(const Config::ExperimentV1& exp)
{
	allParameters params;

	const auto default_opts = Config::ExperimentOptions{};
	const auto options = exp.options.value_or(default_opts);

	/* Model Options */
	params.opts.inclConductanceChanges = options.inclConductanceChanges.get();
	params.opts.inclMembraneNernstPotentialChanges = options.inclMembraneNernstPotentialChanges.get();
	params.opts.inclLongitudinalNernstPotentialsChanges = options.inclLongitudinalNernstPotentialsChanges.get();

	params.opts.enableKV = options.enableKV.get();
	params.opts.enableNaV = options.enableNaV.get();
	params.opts.enableKL = options.enableKL.get();
	params.opts.enableNaL = options.enableNaL.get();
	params.opts.enablePumpK = options.enablePumpK.get();
	params.opts.enablePumpNa = options.enablePumpNa.get();
	params.opts.enableGipeK = options.enableGipeK.get();
	params.opts.enableGipeNa = options.enableGipeNa.get();
	params.opts.enableVariableConductance = options.enableVariableConductance.get();
	params.opts.enableDiffShell = options.enableDiffShell.get();

	/* Time Properties */
	params.t.duration = exp.t.duration;
	params.t.dt = exp.t.dt;

	/* Universal Constants */
	params.constants.PI = atan(1) * 4;
	params.constants.TC = exp.TC; // Temp in C
	params.constants.TK = params.constants.TC + 273.0; // Temp in K
	params.constants.R = 8.314; // Gas Constant in mJ/(K*mmol)
	params.constants.F = 96.485; // Faraday's Constant in C/mmol
	params.constants.RTBYF = params.constants.R * params.constants.TK / params.constants.F; // RT/F Constant in mJ/C = mV
	// params.constants.DNa = 1.33e-8 * (1 + 0.02 * (params.constants.TC - 25)); // *params.constants.TC / 25; // Sodium Diffusion Coefficient in cm^2/ms
	// params.constants.DK = 1.96e-8 * (1 + 0.02 * (params.constants.TC - 25)); // *params.constants.TC / 25; // Potassium Diffusion Coefficient in cm^2/ms
	params.constants.DNa = 1.33e-8 * params.constants.TC / 25; // Sodium Diffusion Coefficient in cm^2/ms
	params.constants.DK = 1.96e-8 * params.constants.TC / 25; // Potassium Diffusion Coefficient in cm^2/ms
	params.constants.rhoe = 0.3; // Extracellular Resistivity in kOhm*cm
	rfl::visit(Config::overloaded{
		[&params](const Config::AFiberConfig& aFiber) { params.constants.minL = aFiber.base.get().length; },
		[&params](const Config::CFiberConfig& cFiber) { params.constants.minL = cFiber.base.get().length; }
	}, exp.fiber.variant());

	double cond_factor = exp.conductance_factor.get();
	spdlog::info("Conductance Factor: {:.02f}", cond_factor);
	params.constants.XNa = (1/cond_factor) * (params.constants.R * params.constants.TK) / (params.constants.F * params.constants.F * params.constants.DNa * 1e6);
	params.constants.XK = (1/cond_factor) * (params.constants.R * params.constants.TK) / (params.constants.F * params.constants.F * params.constants.DK * 1e6);

	rfl::visit(Config::overloaded{
		[&params, exp](const Config::AFiberConfig& aFiber) { BuildAFiber(params, exp, aFiber); },
		[&params, exp](const Config::CFiberConfig& cFiber) { BuildCFiber(params, exp, cFiber); }
	}, exp.fiber.variant());

	/* Concentrations and Potentials */
	params.fiber.Vr = exp.Vrest;
	params.fiber.V0.assign(params.fiber.C, params.fiber.Vr); // TODO: MAKE THIS VARIABLE ALONG AXON
	params.fiber.Nas0 = exp.Nae;
	params.fiber.Nap0 = params.fiber.Nas0;
	params.fiber.Nai0 = exp.Nai;
	params.fiber.Ks0 = exp.Ke;
	params.fiber.Kp0 = params.fiber.Ks0;
	params.fiber.Ki0 = exp.Ki;
	params.fiber.EmNa0 = params.constants.RTBYF * log(params.fiber.Nap0 / params.fiber.Nai0);
	params.fiber.EmK0 = params.constants.RTBYF * log(params.fiber.Kp0 / params.fiber.Ki0);

	return params;
}

void BuildAFiber(allParameters& params, const Config::ExperimentV1& exp, const Config::AFiberConfig& aFiber)
{
	/* Fiber Parameters */
	params.fiber.fiberType = "A";

	bool LS;
	int ctr, in, jp, pn, nr;

	/* Fiber Size */
	auto pat = aFiber.pattern;
	params.fiber.D = pat.diameter_um * 1e-4; // Fiber Diameter in cm
	params.fiber.d[IN] = 0.69 * params.fiber.D; // Ratio from Cohen 2020
	params.fiber.d[JP] = params.fiber.d[IN] * 1.00;
	params.fiber.d[PN] = params.fiber.d[IN] * 0.47826;
	params.fiber.d[NR] = params.fiber.d[IN] * 0.47826;

	// Match MRG/McIntyre/Bellinger 10 um fiber
	params.fiber.dx = 115 * params.fiber.D;

	if (params.opts.enableDiffShell)
	{
		if (!aFiber.pattern.diameter_shell.has_value())
			throw std::invalid_argument("Missing required 'diameter_shell' parameter");

		params.fiber.d_shell = 1e-4 * aFiber.pattern.diameter_shell.value();
		
		if (params.fiber.d_shell <= params.fiber.D)
			throw std::invalid_argument("'diameter_shell' is less than the fiber diameter");
	}
	else
	{
		params.fiber.d_shell = 0;
	}

	// Continuous length, note that there are 2 PN, JP, and NR per repeat (enforce symmetry)
	// Each PN and JP will have the width listed here
	// The continuous section between JP's will have length 2 * params.fiber.W[IN]
	params.fiber.W[NR] = 1e-4;
	params.fiber.W[PN] = 3e-4;
	params.fiber.W[JP] = 46e-4;
	params.fiber.W[IN] = (params.fiber.dx - (params.fiber.W[NR] + 2 * params.fiber.W[PN] + 2 * params.fiber.W[JP])) / 2;

	double repeat_width = params.fiber.W[NR]
		+ 2*params.fiber.W[PN]
		+ 2*params.fiber.W[JP]
		+ 2*params.fiber.W[IN];

	// Sanity check
	// Should never be true since we're not letting the user modify these settings anymore
	if (fabs(repeat_width - params.fiber.dx) > 1e-8)
	{
		spdlog::error("Sum of region widths must match iter-nodal distance!");
		throw std::runtime_error("Sum of region widths must match iter-nodal distance!");
	}

	/* Compartments, Nodes, and Boundaries */
	for (int i = 0; i < 4; i++) {
		int n = pat.n.at(i);
		params.fiber.w[i] = params.fiber.W[i] / n;
		params.fiber.c[i] = n;
	}
	params.fiber.cn = 2 * params.fiber.c[IN] + 2 * params.fiber.c[JP] + 2 * params.fiber.c[PN] + params.fiber.c[NR];

	params.fiber.N = static_cast<int>(ceil(params.constants.minL / params.fiber.dx));
	params.fiber.C = params.fiber.cn * params.fiber.N;
	params.fiber.B = params.fiber.C - 1;
	params.fiber.X = params.fiber.dx * params.fiber.N;

	/* Diameter of JP Compartment Centers (Large to Small) */
	if (params.fiber.c[JP] > 1)
	{
		params.fiber.d_JP.assign(params.fiber.c[JP], 0);
		for (int i = 0; i < params.fiber.d_JP.size(); i++) {
			params.fiber.d_JP[i] = (params.fiber.d[PN] - params.fiber.d[IN]) / (params.fiber.c[JP] + 1) * (i + 1) + params.fiber.d[IN];
		}
	}
	else
	{
		// Use the value hard-coded above
		params.fiber.d_JP.assign(1, params.fiber.d[JP]);
	}

	/* A-Fiber Compartment Type Patterning */
	params.fiber.axonpat.assign(params.fiber.C, 0);
	params.fiber.INidx.assign(2 * params.fiber.c[IN] * params.fiber.N, 0);
	params.fiber.JPidx.assign(2 * params.fiber.c[JP] * params.fiber.N, 0);
	params.fiber.PNidx.assign(2 * params.fiber.c[PN] * params.fiber.N, 0);
	params.fiber.NRidx.assign(params.fiber.c[NR] * params.fiber.N, 0);

	params.fiber.ww.setConstant(params.fiber.C, 0);
	params.fiber.dd.setConstant(params.fiber.C, 0);

	ctr = 0;
	in = 0;
	jp = 0;
	pn = 0;
	nr = 0;
	for (int i = 0; i < params.fiber.C; i++) {
		if (ctr < params.fiber.c[IN]) {
			ctr++;
			params.fiber.INidx[in] = i;
			in++;
			params.fiber.ww[i] = params.fiber.w[IN];
			params.fiber.dd[i] = params.fiber.d[IN];
			params.fiber.axonpat[i] = IN;
		}
		else if (ctr < (params.fiber.c[IN] + params.fiber.c[JP])) {
			ctr++;
			params.fiber.JPidx[jp] = i;
			jp++;
			params.fiber.ww[i] = params.fiber.w[JP];
			params.fiber.axonpat[i] = JP;
		}
		else if (ctr < (params.fiber.c[IN] + params.fiber.c[JP] + params.fiber.c[PN])) {
			ctr++;
			params.fiber.PNidx[pn] = i;
			pn++;
			params.fiber.ww[i] = params.fiber.w[PN];
			params.fiber.dd[i] = params.fiber.d[PN];
			params.fiber.axonpat[i] = PN;
		}
		else if (ctr < (params.fiber.c[IN] + params.fiber.c[JP] + params.fiber.c[PN] + params.fiber.c[NR])) {
			ctr++;
			params.fiber.NRidx[nr] = i;
			nr++;
			params.fiber.ww[i] = params.fiber.w[NR];
			params.fiber.dd[i] = params.fiber.d[NR];
			params.fiber.axonpat[i] = NR;
		}
		else if (ctr < (params.fiber.c[IN] + params.fiber.c[JP] + 2 * params.fiber.c[PN] + params.fiber.c[NR])) {
			ctr++;
			params.fiber.PNidx[pn] = i;
			pn++;
			params.fiber.ww[i] = params.fiber.w[PN];
			params.fiber.dd[i] = params.fiber.d[PN];
			params.fiber.axonpat[i] = PN;
		}
		else if (ctr < (params.fiber.c[IN] + 2 * params.fiber.c[JP] + 2 * params.fiber.c[PN] + params.fiber.c[NR])) {
			ctr++;
			params.fiber.JPidx[jp] = i;
			jp++;
			params.fiber.ww[i] = params.fiber.w[JP];
			params.fiber.axonpat[i] = JP;
		}
		else if (ctr < 2 * params.fiber.c[IN] + 2 * params.fiber.c[JP] + 2 * params.fiber.c[PN] + params.fiber.c[NR]) {
			ctr++;
			params.fiber.INidx[in] = i;
			in++;
			params.fiber.ww[i] = params.fiber.w[IN];
			params.fiber.dd[i] = params.fiber.d[IN];
			params.fiber.axonpat[i] = IN;

			if ((ctr) == params.fiber.cn)
			{
				ctr = 0;
			}
		}
		else {
			throw std::runtime_error("CTR out of range while building axon geometry!");
		}
	}

	ctr = 0;
	LS = true; // large-to-small direction
	for (int i = 0; i < params.fiber.JPidx.size(); i++) {
		if (ctr == params.fiber.c[JP]) {
			ctr = 0;
			LS = !LS;
		}
		if (LS == 1) {
			params.fiber.dd[params.fiber.JPidx[i]] = params.fiber.d_JP[ctr];
		}
		else {
			params.fiber.dd[params.fiber.JPidx[i]] = params.fiber.d_JP[params.fiber.c[JP] - 1 - ctr];
		}
		ctr++;
	}

	/* Actual Fiber Length */
	params.fiber.X = params.fiber.N * params.fiber.dx;

	/* Node and Compartment (Center) Positions */
	params.fiber.xN.assign(params.fiber.N, 0);
	params.fiber.xN[0] = params.fiber.dx / 2;
	for (int i = 1; i < params.fiber.N; i++) {
		params.fiber.xN[i] = params.fiber.xN[i - 1] + params.fiber.dx;
	}

	params.fiber.xC.assign(params.fiber.C, 0);
	params.fiber.xC[0] = params.fiber.w[0] / 2;
	for (int i = 1; i < params.fiber.C; i++) {
		params.fiber.xC[i] = params.fiber.xC[i - 1] + (params.fiber.ww[i - 1] + params.fiber.ww[i]) / 2;
	}

	/* Intra-axonal Compartmental Cross-sectional Areas, Volumes, and Lateral Surface Areas */
	params.fiber.Ai.setConstant(params.fiber.C, 0);
	params.fiber.voli.setConstant(params.fiber.C, 0);
	params.fiber.Am.setConstant(params.fiber.C, 0);

	double tempAi, tempvi, tempAm;

	// Internode
	tempAi = params.constants.PI * (params.fiber.d[IN] / 2) * (params.fiber.d[IN] / 2);
	tempvi = params.fiber.w[IN] * tempAi;
	tempAm = params.constants.PI * params.fiber.d[IN] * params.fiber.w[IN];
	for (int i = 0; i < params.fiber.INidx.size(); i++) {
		params.fiber.Ai[params.fiber.INidx[i]] = tempAi;
		params.fiber.voli[params.fiber.INidx[i]] = tempvi;
		params.fiber.Am[params.fiber.INidx[i]] = tempAm;
	}

	// Juxtaparanode
	for (int i = 0; i < params.fiber.JPidx.size(); i++) {

		params.fiber.Ai[params.fiber.JPidx[i]] = params.constants.PI * (params.fiber.dd[params.fiber.JPidx[i]] / 2) * (params.fiber.dd[params.fiber.JPidx[i]] / 2);
		params.fiber.voli[params.fiber.JPidx[i]] = params.fiber.w[JP] * params.fiber.Ai[params.fiber.JPidx[i]];
		params.fiber.Am[params.fiber.JPidx[i]] = params.constants.PI * params.fiber.dd[params.fiber.JPidx[i]] * params.fiber.w[JP];

	}

	// Paranode
	tempAi = params.constants.PI * (params.fiber.d[PN] / 2) * (params.fiber.d[PN] / 2);
	tempvi = params.fiber.w[PN] * tempAi;
	tempAm = params.constants.PI * params.fiber.d[PN] * params.fiber.w[PN];
	for (int i = 0; i < params.fiber.PNidx.size(); i++) {
		params.fiber.Ai[params.fiber.PNidx[i]] = tempAi;
		params.fiber.voli[params.fiber.PNidx[i]] = tempvi;
		params.fiber.Am[params.fiber.PNidx[i]] = tempAm;
	}

	// Node
	tempAi = params.constants.PI * (params.fiber.d[NR] / 2) * (params.fiber.d[NR] / 2);
	tempvi = params.fiber.w[NR] * tempAi;
	tempAm = params.constants.PI * params.fiber.d[NR] * params.fiber.w[NR];
	for (int i = 0; i < params.fiber.NRidx.size(); i++) {
		params.fiber.Ai[params.fiber.NRidx[i]] = tempAi;
		params.fiber.voli[params.fiber.NRidx[i]] = tempvi;
		params.fiber.Am[params.fiber.NRidx[i]] = tempAm;
	}

	/* Membrane Capacitance */
	params.fiber.cm = aFiber.base.get().Cm; // Membrane Capacitance per Area in uF/cm^2
	params.fiber.Cm.setConstant(params.fiber.C, 0);
	params.fiber.twoCmOverdt.setConstant(params.fiber.C, 0);
	for ( int i = 0; i < params.fiber.C; i++ ) {
		params.fiber.Cm[ i ] = params.fiber.cm * params.fiber.Am[ i ];
		params.fiber.twoCmOverdt[ i ] = 2 * params.fiber.Cm[ i ] / params.t.dt;
	}

	/* Periaxonal Space and Myelin Properties */
	// MRG Values?
	// params.fiber.sp[NR] = (params.fiber.D - params.fiber.d[NR]) / 2;
	// params.fiber.sp[PN] = 12.5e-7/2;
	// params.fiber.sp[JP] = 12.5e-7;
	// params.fiber.sp[IN] = 12.5e-7;
	// params.fiber.nml = 2 * round(10.5e4 * params.fiber.d[IN]);

	// Bellinger Values
	params.fiber.sp[NR] = 1.9e-4;
	params.fiber.sp[PN] = 0.0025e-4;
	params.fiber.sp[JP] = 0.008e-4;
	params.fiber.sp[IN] = params.fiber.sp[JP];
	params.fiber.nml = 120;

	params.fiber.nmm = 2 * params.fiber.nml;

	/* Periaxonal Compartmental Cross-sectional Areas, Volumes, and Lateral Surface Areas AND Schwann Cell Conductance and Capacitance */
	params.fiber.Ap.setConstant(params.fiber.C, 0);
	params.fiber.volp.setConstant(params.fiber.C, 0);
	params.fiber.Ab.setConstant(params.fiber.C, 0);
	params.fiber.Cb.setConstant(params.fiber.C, 0);
	params.fiber.twoCbOverdt.setConstant(params.fiber.C, 0);
	params.fiber.GbNa.setConstant(params.fiber.C, 0);
	params.fiber.GbK.setConstant(params.fiber.C, 0);
	params.fiber.As.setConstant(params.fiber.C, 0);
	params.fiber.vols.setConstant(params.fiber.C, 0);

	// params.fiber.gb = 1; // mS / cm2, MRG 2002
	// params.fiber.gb = 0.1; // mS / cm2, Cohen 2020
	params.fiber.gb = aFiber.base.get().Gb;
	params.fiber.cb = aFiber.base.get().Cb; // MRG 2002

	double tempAp, tempvp, tempAb, tempAs, tempVs;

	// Internode
	double d = params.fiber.d[IN];
	double sp = params.fiber.sp[IN];
	tempAp = params.constants.PI * (params.fiber.d[IN] * params.fiber.sp[IN] + params.fiber.sp[IN] * params.fiber.sp[IN]);
	tempvp = params.fiber.w[IN] * tempAp;
	tempAb = params.constants.PI * params.fiber.w[IN] * (params.fiber.d[IN] + 2 * params.fiber.sp[IN]);
	tempAs = params.constants.PI * (pow(params.fiber.d_shell/2, 2) - (pow(d/2 , 2) + d*sp + pow(sp, 2)));
	tempVs = params.fiber.w[IN] * tempAs;
	for (int i = 0; i < params.fiber.INidx.size(); i++) {
		params.fiber.Ap[params.fiber.INidx[i]] = tempAp;
		params.fiber.volp[params.fiber.INidx[i]] = tempvp;
		params.fiber.Ab[params.fiber.INidx[i]] = tempAb;

		params.fiber.Cb[params.fiber.INidx[i]] = params.fiber.cb * params.fiber.Ab[params.fiber.INidx[i]] / params.fiber.nmm;
		params.fiber.twoCbOverdt[params.fiber.INidx[i]] = 2 * params.fiber.Cb[params.fiber.INidx[i]] / params.t.dt;
		if (params.opts.enableGipeNa) {
			params.fiber.GbNa[params.fiber.INidx[i]] = params.fiber.gb / params.fiber.nmm / 2 * tempAb;
		}
		if (params.opts.enableGipeK) {
			params.fiber.GbK[params.fiber.INidx[i]] = params.fiber.gb / params.fiber.nmm / 2 * tempAb;
		}

		if (params.opts.enableDiffShell)
		{
			params.fiber.As[params.fiber.INidx[i]] = tempAs;
			params.fiber.vols[params.fiber.INidx[i]] = tempVs;
		}
	}

	// Juxtaparanode
	for (int i = 0; i < params.fiber.JPidx.size(); i++) {
		params.fiber.Ap[params.fiber.JPidx[i]] = params.constants.PI * (params.fiber.dd[params.fiber.JPidx[i]] * params.fiber.sp[JP] + params.fiber.sp[JP] * params.fiber.sp[JP]);
		params.fiber.volp[params.fiber.JPidx[i]] = params.fiber.w[JP] * params.fiber.Ap[params.fiber.JPidx[i]];
		params.fiber.Ab[params.fiber.JPidx[i]] = params.constants.PI * params.fiber.w[JP] * (params.fiber.dd[params.fiber.JPidx[i]] + 2 * params.fiber.sp[JP]);

		params.fiber.Cb[params.fiber.JPidx[i]] = params.fiber.cb * params.fiber.Ab[params.fiber.JPidx[i]] / params.fiber.nmm;
		params.fiber.twoCbOverdt[params.fiber.JPidx[i]] = 2 * params.fiber.Cb[params.fiber.JPidx[i]] / params.t.dt;
		if (params.opts.enableGipeNa) {
			params.fiber.GbNa[params.fiber.JPidx[i]] = params.fiber.gb / params.fiber.nmm / 2 * params.fiber.Ab[params.fiber.JPidx[i]];
		}
		if (params.opts.enableGipeK) {
			params.fiber.GbK[params.fiber.JPidx[i]] = params.fiber.gb / params.fiber.nmm / 2 * params.fiber.Ab[params.fiber.JPidx[i]];
		}

		if (params.opts.enableDiffShell)
		{
			d = params.fiber.dd[params.fiber.JPidx[i]];
			sp = params.fiber.sp[JP];
			params.fiber.As[params.fiber.JPidx[i]] = params.constants.PI * (pow(params.fiber.d_shell/2, 2) - (pow(d/2 , 2) + d*sp + pow(sp, 2)));
			params.fiber.vols[params.fiber.JPidx[i]] = params.fiber.w[JP] * params.fiber.As[params.fiber.JPidx[i]];
		}
	}

	// Paranode
	d = params.fiber.d[PN];
	sp = params.fiber.sp[PN];
	tempAp = params.constants.PI * (params.fiber.d[PN] * params.fiber.sp[PN] + params.fiber.sp[PN] * params.fiber.sp[PN]);
	tempvp = params.fiber.w[PN] * tempAp;
	tempAb = params.constants.PI * params.fiber.w[PN] * (params.fiber.d[PN] + 2 * params.fiber.sp[PN]);
	tempAs = params.constants.PI * (pow(params.fiber.d_shell/2, 2) - (pow(d/2 , 2) + d*sp + pow(sp, 2)));
	tempVs = params.fiber.w[PN] * tempAs;
	for (int i = 0; i < params.fiber.PNidx.size(); i++) {
		params.fiber.Ap[params.fiber.PNidx[i]] = tempAp;
		params.fiber.volp[params.fiber.PNidx[i]] = tempvp;
		params.fiber.Ab[params.fiber.PNidx[i]] = tempAb;

		params.fiber.Cb[params.fiber.PNidx[i]] = params.fiber.cb * params.fiber.Ab[params.fiber.PNidx[i]] / params.fiber.nmm;
		params.fiber.twoCbOverdt[params.fiber.PNidx[i]] = 2 * params.fiber.Cb[params.fiber.PNidx[i]] / params.t.dt;
		if (params.opts.enableGipeNa) {
			params.fiber.GbNa[params.fiber.PNidx[i]] = params.fiber.gb / params.fiber.nmm / 2 * tempAb;
		}
		if (params.opts.enableGipeK) {
			params.fiber.GbK[params.fiber.PNidx[i]] = params.fiber.gb / params.fiber.nmm / 2 * tempAb;
		}

		if (params.opts.enableDiffShell)
		{
			params.fiber.As[params.fiber.PNidx[i]] = tempAs;
			params.fiber.vols[params.fiber.PNidx[i]] = tempVs;
		}
	}

	// Node
	d = params.fiber.d[NR];
	sp = params.fiber.sp[NR];
	tempAp = params.constants.PI * (params.fiber.d[NR] * params.fiber.sp[NR] + params.fiber.sp[NR] * params.fiber.sp[NR]);
	tempvp = params.fiber.w[NR] * tempAp;
	tempAb = params.constants.PI * params.fiber.w[NR] * (params.fiber.d[NR] + 2 * params.fiber.sp[NR]);
	tempAs = params.constants.PI * (pow(params.fiber.d_shell/2, 2) - (pow(d/2 , 2) + d*sp + pow(sp, 2)));
	tempVs = params.fiber.w[NR] * tempAs;
	for (int i = 0; i < params.fiber.NRidx.size(); i++) {
		params.fiber.Ap[params.fiber.NRidx[i]] = tempAp;
		params.fiber.volp[params.fiber.NRidx[i]] = tempvp;
		params.fiber.Ab[params.fiber.NRidx[i]] = tempAb;

		params.fiber.Cb[params.fiber.NRidx[i]] = params.fiber.cb * params.fiber.Ab[params.fiber.NRidx[i]];
		params.fiber.twoCbOverdt[params.fiber.NRidx[i]] = 2 * params.fiber.Cb[params.fiber.NRidx[i]] / params.t.dt;
		if (params.opts.enableGipeNa) {
			params.fiber.GbNa[params.fiber.NRidx[i]] = params.fiber.gb / params.fiber.nmm / 2 * tempAb;
		}
		if (params.opts.enableGipeK) {
			params.fiber.GbK[params.fiber.NRidx[i]] = params.fiber.gb / params.fiber.nmm / 2 * tempAb;
		}

		// OK for MRG -- they don't have a peri-axonal compartment above the NR
		params.fiber.Cb[params.fiber.NRidx[i]] = 0;
		params.fiber.twoCbOverdt[params.fiber.NRidx[i]] = 0;
		params.fiber.GbNa[params.fiber.NRidx[i]] = 0.1;
		params.fiber.GbK[params.fiber.NRidx[i]] = 0.1;

		if (params.opts.enableDiffShell)
		{
			params.fiber.As[params.fiber.NRidx[i]] = tempAs;
			params.fiber.vols[params.fiber.NRidx[i]] = tempVs;
		}
	}
}

void BuildCFiber(allParameters& params, const Config::ExperimentV1& exp, const Config::CFiberConfig& cFiber)
{
	params.fiber.fiberType = "C";

	/* Fiber Size */
	auto pat = cFiber.pattern;
	params.fiber.D = pat.diameter_um * 1e-4; // Fiber Diameter in cm
	params.fiber.d[CC] = params.fiber.D;

	if (params.opts.enableDiffShell)
	{
		if (!cFiber.pattern.diameter_shell.has_value())
			throw std::invalid_argument("Missing required 'diameter_shell' parameter");

		params.fiber.d_shell = 1e-4 * cFiber.pattern.diameter_shell.value();

		if (params.fiber.d_shell <= params.fiber.D)
			throw std::invalid_argument("'diameter_shell' is less than the fiber diameter");
	}
	else
	{
		params.fiber.d_shell = 0;
	}

	params.fiber.w[CC] = pat.comp_width_um * 1e-4; // 0.005; // Compartment width in cm = 50 um;

	/* Compartments and Boundaries */
	params.fiber.C = int(ceil(params.constants.minL / params.fiber.w[CC]));
	params.fiber.B = params.fiber.C - 1;

	/* Actual Fiber Length */
	params.fiber.X = params.fiber.w[CC] * params.fiber.C;

	params.fiber.axonpat.assign(params.fiber.C, CC);

	/* Compartment (Center) Positions */
	params.fiber.xC.assign(params.fiber.C, 0);
	params.fiber.xC[0] = params.fiber.w[CC] / 2;
	for (int i = 1; i < params.fiber.C; i++) {
		params.fiber.xC[i] = params.fiber.xC[i - 1] + params.fiber.w[CC];
	}

	/* Intra-axonal Compartmental Cross-Sectional Areas */
	double tempAi = params.constants.PI * (params.fiber.d[CC] / 2) * (params.fiber.d[CC] / 2);
	params.fiber.Ai.setConstant(params.fiber.C, tempAi);

	/* Intra-axonal Compartmental Volumes */
	double tempvoli = params.fiber.w[CC] * tempAi;
	params.fiber.voli.setConstant(params.fiber.C, tempvoli);

	/* Intra-axonal Compartmental Lateral Surface Area */
	double tempAm = params.constants.PI * params.fiber.w[CC] * params.fiber.d[CC];
	params.fiber.Am.setConstant(params.fiber.C, tempAm);

	/* Membrane Capacitance */
	params.fiber.cm = cFiber.base.get().Cm; // Membrane Capacitance per Area in uF/cm^2
	double tempCm = params.fiber.cm * tempAm;
	params.fiber.Cm.setConstant(params.fiber.C, tempCm);

	/* Periaxonal Space and Myelin Properties */
	params.fiber.sp[CC] = 14.5e-7; // OR 12.5e-7;

	/* Periaxonal Compartmental Cross-sectional Areas */
	double tempAp = params.constants.PI * (params.fiber.d[CC] * params.fiber.sp[CC] + params.fiber.sp[CC] * params.fiber.sp[CC]);
	params.fiber.Ap.setConstant(params.fiber.C, tempAp);

	/* Periaxonal Compartmental Volumes */
	double tempvolp = params.fiber.w[CC] * tempAp;
	params.fiber.volp.setConstant(params.fiber.C, tempvolp);

	/* Periaxonal Compartmental Lateral Surface Area */
	double tempAb = params.constants.PI * params.fiber.w[CC] * (params.fiber.d[CC] + 2 * params.fiber.sp[CC]);
	params.fiber.Ab.setConstant(params.fiber.C, tempAb);

	/* Schwann Cell Membrane Capacitance */
	double tempCb = params.fiber.cm * tempAb;
	params.fiber.Cb.setConstant(params.fiber.C, tempCb);

	double tempAs = 0;
	if (params.opts.enableDiffShell)
		tempAs = params.constants.PI * (pow(params.fiber.d_shell/2, 2) - (pow(params.fiber.d[CC]/2 , 2) + params.fiber.d[CC]*params.fiber.sp[CC] + pow(params.fiber.sp[CC], 2)));
	params.fiber.As.setConstant(params.fiber.C, tempAs);

	double tempVs = params.fiber.w[CC] * tempAs;
	params.fiber.vols.setConstant(params.fiber.C, tempVs);

	params.fiber.twoCmOverdt.setConstant(params.fiber.C, 0);
	params.fiber.twoCbOverdt.setConstant(params.fiber.C, 0);
	for (int i = 0; i < params.fiber.C; i++) {
		params.fiber.twoCmOverdt[i] = 2 * params.fiber.Cm[i] / params.t.dt;
		params.fiber.twoCbOverdt[i] = 2 * params.fiber.Cb[i] / params.t.dt;
	}

	/* Schwann Cell Membrance Conductance */
	params.fiber.gb = cFiber.base.get().Gb; // Schwann Cell Membrane Conductivity in mS/cm^2 (Cohen 2020)
	double tempGbNa = params.fiber.gb / 2 * tempAb;
	double tempGbK = params.fiber.gb / 2 * tempAb;

	params.fiber.GbNa.setConstant(params.fiber.C, tempGbNa);
	params.fiber.GbK.setConstant(params.fiber.C, tempGbK);
}


allVariables initializeNewVariables(allParameters params, const Config::ExperimentV1& exp) {
	allVariables vars;

	vars.tidx = 0;

	for (auto& vec: vars.V)	vec.setConstant(params.fiber.C, params.fiber.Vr);
	for (auto& vec: vars.Vi)	vec.setConstant(params.fiber.C, params.fiber.Vr);
	for (auto& vec: vars.Vp)	vec.setConstant(params.fiber.C, 0);
	for (auto& vec: vars.Ve)	vec.setConstant(params.fiber.C, 0);

	vars.Iinj[0] = 0;
	vars.Iinj[1] = 0;

	for (auto& vec: vars.GmNa)	vec.setConstant(params.fiber.C, 0);
	for (auto& vec: vars.GmK)		vec.setConstant(params.fiber.C, 0);
	for (auto& vec: vars.PumpNa)	vec.setConstant(params.fiber.C, 0);
	for (auto& vec: vars.PumpK)	vec.setConstant(params.fiber.C, 0);

	for (auto& vec: vars.ImNa_)	vec.setConstant(params.fiber.C, 0);
	for (auto& vec: vars.ImK_)	vec.setConstant(params.fiber.C, 0);
	for (auto& vec: vars.IbNa_)	vec.setConstant(params.fiber.C, 0);
	for (auto& vec: vars.IbK_)	vec.setConstant(params.fiber.C, 0);

	for (auto& vec: vars.IiNa_)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.IiK_)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.IpNa_)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.IpK_)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.IsNa_)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.IsK_)	vec.setConstant(params.fiber.B, 0);

	vars.Nai.setConstant(params.fiber.C, params.fiber.Nai0);
	vars.Nap.setConstant(params.fiber.C, params.fiber.Nap0);
	vars.Nas.setConstant(params.fiber.C, params.fiber.Nas0);

	vars.Ki.setConstant(params.fiber.C, params.fiber.Ki0);
	vars.Kp.setConstant(params.fiber.C, params.fiber.Kp0);
	vars.Ks.setConstant(params.fiber.C, params.fiber.Ks0);

	for (auto& vec: vars.EiNa)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.EmNa)	vec.setConstant(params.fiber.C, params.fiber.EmNa0);
	for (auto& vec: vars.EpNa)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.EbNa)	vec.setConstant(params.fiber.C, 0);
	for (auto& vec: vars.EsNa)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.EiK)		vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.EmK)		vec.setConstant(params.fiber.C, params.fiber.EmK0);
	for (auto& vec: vars.EpK)		vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.EbK)		vec.setConstant(params.fiber.C, 0);
	for (auto& vec: vars.EsK)		vec.setConstant(params.fiber.B, 0);

	// Use the rhol value from the JSON as the default
	// If enableVariableConductance is disabled, it won't be overwritten
	// double rhol = exp["fiber"].value("rhol", 0.0);
	double rhol = rfl::visit(Config::overloaded{
		[](const Config::AFiberConfig& a) { return a.base.get().rhol; },
		[](const Config::CFiberConfig& c) { return c.base.get().rhol; },
	}, exp.fiber.variant());

	rhol *= 2;	// Since both ions are in parallel
	rhol /= exp.conductance_factor.get();

	vars.rhoiNa.setConstant(params.fiber.C, rhol);
	vars.rhopNa.setConstant(params.fiber.C, rhol);
	vars.rhosNa.setConstant(params.fiber.C, rhol);
	vars.rhoiK.setConstant(params.fiber.C, rhol);
	vars.rhopK.setConstant(params.fiber.C, rhol);
	vars.rhosK.setConstant(params.fiber.C, rhol);

	for (auto& vec: vars.GiNa)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.GpNa)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.GsNa)	vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.GiK)		vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.GpK)		vec.setConstant(params.fiber.B, 0);
	for (auto& vec: vars.GsK)		vec.setConstant(params.fiber.B, 0);

	calculateGiNa(&params, &vars);
	calculateGpNa(&params, &vars);
	calculateGiK(&params, &vars);
	calculateGpK(&params, &vars);

	if (params.opts.enableDiffShell)
	{
		calculateGsNa(&params, &vars);
		calculateGsK(&params, &vars);
	}

	return vars;
}
