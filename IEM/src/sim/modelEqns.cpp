/* Fiber Modeling
File: modelEqns.cpp
Author: Grace Foxworthy
*/

#include <cmath>
#include <eigen3/Eigen/SparseCore>
#include <eigen3/Eigen/SparseLU>
#include <eigen3/unsupported/Eigen/SparseExtra>

#include <H5Cpp.h>
#include <spdlog/spdlog.h>

#include "definitions.h"
#include "modelEqns.h"

#include "IonChannels/Leak.h"
#include "IonChannels/MIRZ.h"
#include "IonChannels/MCINTYRE.h"
#include "IonChannels/MRG02.h"
#include "IonChannels/TIGER.h"
#include "IonChannels/BELLINGER.h"

template <typename SolverT>
SolverStats modelTimeStep(double t, allParameters* paramsPtr, SolverT& solver, allVariables* varsPtr, std::vector<Stimulation>& stims, std::unique_ptr<APInjection>& ap_inj)
{
	varsPtr->Ve[0] = varsPtr->Ve[1];	// Extracellular voltage, referenced to distance extracellular electrode
	varsPtr->Ve[1].setConstant(paramsPtr->fiber.C, 0);
	for (auto& stim: stims)
	{
		stim.stim(t, *varsPtr, *paramsPtr);
	}
	varsPtr->Iinj[0] = varsPtr->Iinj[1];
	varsPtr->Iinj[1] = 0;
	if (ap_inj)
	{
		ap_inj->inject(t, *paramsPtr, *varsPtr);
	}

	/* Calculate Concentration Changes */
	calculateNai(paramsPtr, varsPtr);
	calculateKi(paramsPtr, varsPtr);

	calculateNap(paramsPtr, varsPtr);
	calculateKp(paramsPtr, varsPtr);

	if (paramsPtr->opts.enableDiffShell)
	{
		calculateNas(paramsPtr, varsPtr);
		calculateKs(paramsPtr, varsPtr);
	}

	varsPtr->GmNa[0] = varsPtr->GmNa[1];
	varsPtr->GmK[0] = varsPtr->GmK[1];
	calculateMembraneFlux(paramsPtr, varsPtr);

	/* Calculate New Nernst Potentials */
	if (paramsPtr->opts.inclMembraneNernstPotentialChanges) {
		varsPtr->EmNa[0] = varsPtr->EmNa[1];
		varsPtr->EmK[0] = varsPtr->EmK[1];
		varsPtr->EbNa[0] = varsPtr->EbNa[1];
		varsPtr->EbK[0] = varsPtr->EbK[1];

		if (!paramsPtr->ablate.contains("EmNa")) calculateEmNa(paramsPtr, varsPtr);
		if (!paramsPtr->ablate.contains("EmK")) calculateEmK(paramsPtr, varsPtr);
		calculateEbNa(paramsPtr, varsPtr);
		calculateEbK(paramsPtr, varsPtr);
	}

	if (paramsPtr->opts.inclLongitudinalNernstPotentialsChanges) {
		varsPtr->EiNa[0] = varsPtr->EiNa[1];
		varsPtr->EiK[0] = varsPtr->EiK[1];
		varsPtr->EpNa[0] = varsPtr->EpNa[1];
		varsPtr->EpK[0] = varsPtr->EpK[1];

		if (!paramsPtr->ablate.contains("EiNa")) calculateEiNa(paramsPtr, varsPtr);
		if (!paramsPtr->ablate.contains("EiK")) calculateEiK(paramsPtr, varsPtr);
		if (!paramsPtr->ablate.contains("EpNa")) calculateEpNa(paramsPtr, varsPtr);
		if (!paramsPtr->ablate.contains("EpK")) calculateEpK(paramsPtr, varsPtr);

		if (paramsPtr->opts.enableDiffShell)
		{
			varsPtr->EsNa[0] = varsPtr->EsNa[1];
			varsPtr->EsK[0] = varsPtr->EsK[1];

			calculateEsNa(paramsPtr, varsPtr);
			calculateEsK(paramsPtr, varsPtr);
		}
	}

	/* Calculate New Conductances */
	if (paramsPtr->opts.inclConductanceChanges) {
		varsPtr->GiNa[0] = varsPtr->GiNa[1];
		varsPtr->GiK[0] = varsPtr->GiK[1];
		varsPtr->GpNa[0] = varsPtr->GpNa[1];
		varsPtr->GpK[0] = varsPtr->GpK[1];

		if (!paramsPtr->ablate.contains("GiNa")) calculateGiNa(paramsPtr, varsPtr);
		if (!paramsPtr->ablate.contains("GiK")) calculateGiK(paramsPtr, varsPtr);
		if (!paramsPtr->ablate.contains("GpNa")) calculateGpNa(paramsPtr, varsPtr);
		if (!paramsPtr->ablate.contains("GpK")) calculateGpK(paramsPtr, varsPtr);

		if (paramsPtr->opts.enableDiffShell)
		{
			varsPtr->GsNa[0] = varsPtr->GsNa[1];
			varsPtr->GsK[0] = varsPtr->GsK[1];

			calculateGsNa(paramsPtr, varsPtr);
			calculateGsK(paramsPtr, varsPtr);
		}
	}

	/* Calculate Intra-axonal and Periaxonal Potentials */
	varsPtr->Vi[0] = varsPtr->Vi[1];	// Intra-axonal voltage, referenced to distance extracellular electrode
	varsPtr->Vp[0] = varsPtr->Vp[1];	// Peri-axonal voltage, referenced to distance extracellular electrode
	varsPtr->PumpK[0] = varsPtr->PumpK[1];
	varsPtr->PumpNa[0] = varsPtr->PumpNa[1];
	SolverStats stats = solveCrankNicolsonMethod(paramsPtr, solver, varsPtr);

	// Calculate values that are driven by the voltage
	varsPtr->V[0] = varsPtr->V[1];		// V === Vi - Vp	(modern standard, HH uses opposite polarity)
	varsPtr->IiNa_[0] = varsPtr->IiNa_[1];
	varsPtr->IiK_[0] = varsPtr->IiK_[1];
	varsPtr->IpNa_[0] = varsPtr->IpNa_[1];
	varsPtr->IpK_[0] = varsPtr->IpK_[1];
	varsPtr->IbNa_[0] = varsPtr->IbNa_[1];
	varsPtr->IbK_[0] = varsPtr->IbK_[1];
	varsPtr->ImNa_[0] = varsPtr->ImNa_[1];
	varsPtr->ImK_[0] = varsPtr->ImK_[1];
	calculateVm(paramsPtr, varsPtr);
	calculateIi(paramsPtr, varsPtr);
	calculateIp(paramsPtr, varsPtr);
	calculateIb(paramsPtr, varsPtr);
	calculateIm(paramsPtr, varsPtr);

	if (paramsPtr->opts.enableDiffShell)
	{
		varsPtr->IsNa_[0] = varsPtr->IsNa_[1];
		varsPtr->IsK_[0] = varsPtr->IsK_[1];

		calculateIs(paramsPtr, varsPtr);
	}

	calculateDerivedValues(paramsPtr, varsPtr);

	return stats;
};

/* Ion Concentrations */
void calculateNai(allParameters* paramsPtr, allVariables* varsPtr) {

	const auto& Im0 = varsPtr->ImNa_.at(0);
	const auto& Im1 = varsPtr->ImNa_.at(1);

	const auto& Ii0 = varsPtr->IiNa_.at(0);
	const auto& Ii1 = varsPtr->IiNa_.at(1);

	const auto Im = ((Im0 + Im1) / 2.0).eval();
	const auto Ii = ((Ii0 + Ii1) / 2.0).eval();

	Eigen::VectorXd dNai = -Im;
	dNai.head(paramsPtr->fiber.B) -= Ii;
	dNai.tail(paramsPtr->fiber.B) += Ii;

	const double scale = paramsPtr->t.dt * 1e-6 / paramsPtr->constants.F;
	varsPtr->Nai.array() += scale * dNai.array() / paramsPtr->fiber.voli.array();
	varsPtr->Nai = varsPtr->Nai.cwiseMax(1e-3);
};

void calculateKi(allParameters* paramsPtr, allVariables* varsPtr) {

	const auto& Im0 = varsPtr->ImK_.at(0);
	const auto& Im1 = varsPtr->ImK_.at(1);

	const auto& Ii0 = varsPtr->IiK_.at(0);
	const auto& Ii1 = varsPtr->IiK_.at(1);

	const auto Im = ((Im0 + Im1) / 2.0).eval();
	const auto Ii = ((Ii0 + Ii1) / 2.0).eval();

	Eigen::VectorXd dKi = -Im;
	dKi.head(paramsPtr->fiber.B) -= Ii;
	dKi.tail(paramsPtr->fiber.B) += Ii;

	const double scale = paramsPtr->t.dt * 1e-6 / paramsPtr->constants.F;
	varsPtr->Ki.array() += scale * dKi.array() / paramsPtr->fiber.voli.array();
	varsPtr->Ki = varsPtr->Ki.cwiseMax(1e-3);

};

void calculateNap(allParameters* paramsPtr, allVariables* varsPtr) {
	const auto& Im0 = varsPtr->ImNa_.at(0);
	const auto& Im1 = varsPtr->ImNa_.at(1);

	const auto& Ip0 = varsPtr->IpNa_.at(0);
	const auto& Ip1 = varsPtr->IpNa_.at(1);

	const auto& Ib0 = varsPtr->IbNa_.at(0);
	const auto& Ib1 = varsPtr->IbNa_.at(1);

	const auto Im = ((Im0 + Im1) / 2.0).eval();
	const auto Ip = ((Ip0 + Ip1) / 2.0).eval();
	const auto Ib = ((Ib0 + Ib1) / 2.0).eval();

	Eigen::VectorXd dNap = Im - Ib;
	dNap.head(paramsPtr->fiber.B) -= Ip;
	dNap.tail(paramsPtr->fiber.B) += Ip;

	const double scale = paramsPtr->t.dt * 1e-6 / paramsPtr->constants.F;
	varsPtr->Nap.array() += scale * dNap.array() / paramsPtr->fiber.volp.array();
	varsPtr->Nap = varsPtr->Nap.cwiseMax(1e-3);
};

void calculateKp(allParameters* paramsPtr, allVariables* varsPtr) {
	const auto& Im0 = varsPtr->ImK_.at(0);
	const auto& Im1 = varsPtr->ImK_.at(1);

	const auto& Ip0 = varsPtr->IpK_.at(0);
	const auto& Ip1 = varsPtr->IpK_.at(1);

	const auto& Ib0 = varsPtr->IbK_.at(0);
	const auto& Ib1 = varsPtr->IbK_.at(1);

	const auto Im = ((Im0 + Im1) / 2.0).eval();
	const auto Ip = ((Ip0 + Ip1) / 2.0).eval();
	const auto Ib = ((Ib0 + Ib1) / 2.0).eval();

	Eigen::VectorXd dKp = Im - Ib;
	dKp.head(paramsPtr->fiber.B) -= Ip;
	dKp.tail(paramsPtr->fiber.B) += Ip;

	const double scale = paramsPtr->t.dt * 1e-6 / paramsPtr->constants.F;
	varsPtr->Kp.array() += scale * dKp.array() / paramsPtr->fiber.volp.array();
	varsPtr->Kp = varsPtr->Kp.cwiseMax(1e-3);
};

void calculateNas(allParameters* paramsPtr, allVariables* varsPtr)
{
	const auto& Ib0 = varsPtr->IbNa_.at(0);
	const auto& Ib1 = varsPtr->IbNa_.at(1);

	const auto Is0 = varsPtr->IsNa_.at(0);
	const auto Is1 = varsPtr->IsNa_.at(1);

	const auto Ib = ((Ib0 + Ib1) / 2.0).eval();
	const auto Is = ((Is0 + Is1) / 2.0).eval();

	Eigen::VectorXd dNas = Ib;
	dNas.head(paramsPtr->fiber.B) -= Is;
	dNas.tail(paramsPtr->fiber.B) += Is;

	const double scale = paramsPtr->t.dt * 1e-6 / paramsPtr->constants.F;
	varsPtr->Nas.array() += scale * dNas.array() / paramsPtr->fiber.vols.array();
	varsPtr->Nas = varsPtr->Nas.cwiseMax(1e-3);
}

void calculateKs(allParameters* paramsPtr, allVariables* varsPtr)
{
	const auto& Ib0 = varsPtr->IbK_.at(0);
	const auto& Ib1 = varsPtr->IbK_.at(1);

	const auto Is0 = varsPtr->IsK_.at(0);
	const auto Is1 = varsPtr->IsK_.at(1);

	const auto Ib = ((Ib0 + Ib1) / 2.0).eval();
	const auto Is = ((Is0 + Is1) / 2.0).eval();

	Eigen::VectorXd dKs = Ib;
	dKs.head(paramsPtr->fiber.B) -= Is;
	dKs.tail(paramsPtr->fiber.B) += Is;

	const double scale = paramsPtr->t.dt * 1e-6 / paramsPtr->constants.F;
	varsPtr->Ks.array() += scale * dKs.array() / paramsPtr->fiber.vols.array();
	varsPtr->Ks = varsPtr->Ks.cwiseMax(1e-3);
}

/* Membrane Currents */
void calculateMembraneFlux(allParameters* paramsPtr, allVariables* varsPtr) {

	leak_fx(paramsPtr, varsPtr);

	MIRZ::FX(paramsPtr, varsPtr);
	MCINTYRE::FX(paramsPtr, varsPtr);
	MRG02::FX(paramsPtr, varsPtr);
	TIGER::FX(paramsPtr, varsPtr);
	BELLINGER::FX(paramsPtr, varsPtr);

	Eigen::VectorXd GmNa; GmNa.setZero(paramsPtr->fiber.C);
	Eigen::VectorXd GmK; GmK.setZero(paramsPtr->fiber.C);
	Eigen::VectorXd PumpNa; PumpNa.setZero(paramsPtr->fiber.C);
	Eigen::VectorXd PumpK; PumpK.setZero(paramsPtr->fiber.C);

	std::vector<std::vector<IIonChParams*>> chs;
	chs.reserve(6);
	chs.push_back(std::vector<IIonChParams*>{&varsPtr->ionChannels.leak.leak});
	chs.push_back(MIRZ::LS(&varsPtr->ionChannels));
	chs.push_back(MCINTYRE::LS(&varsPtr->ionChannels));
	chs.push_back(MRG02::LS(&varsPtr->ionChannels));
	chs.push_back(TIGER::LS(&varsPtr->ionChannels));
	chs.push_back(BELLINGER::LS(&varsPtr->ionChannels));

	const auto flat = chs | std::views::join;
	for (const auto ch : flat)
	{
		GmNa += ch->GNa;
		GmK += ch->GK;
		PumpNa += ch->INa;
		PumpK += ch->IK;
	}

	varsPtr->GmNa[1] = GmNa.array() * paramsPtr->fiber.Am.array();
	varsPtr->GmK[1] = GmK.array() * paramsPtr->fiber.Am.array();
	varsPtr->PumpNa[1] = PumpNa.array() * paramsPtr->fiber.Am.array();
	varsPtr->PumpK[1] = PumpK.array() * paramsPtr->fiber.Am.array();
};

/* Nernst Potentials */
void calculateEmNa(allParameters* paramsPtr, allVariables* varsPtr) {
	varsPtr->EmNa[1] = paramsPtr->constants.RTBYF * Eigen::log(varsPtr->Nap.array() / varsPtr->Nai.array());
};

void calculateEmK(allParameters* paramsPtr, allVariables* varsPtr) {
	varsPtr->EmK[1] = paramsPtr->constants.RTBYF * Eigen::log(varsPtr->Kp.array() / varsPtr->Ki.array());
};

void calculateEiNa(allParameters* paramsPtr, allVariables* varsPtr) {
	const auto B = paramsPtr->fiber.B;
	varsPtr->EiNa[1] = paramsPtr->constants.RTBYF * Eigen::log(varsPtr->Nai.tail(B).array() / varsPtr->Nai.head(B).array());
};

void calculateEiK(allParameters* paramsPtr, allVariables* varsPtr) {
	const auto B = paramsPtr->fiber.B;
	varsPtr->EiK[1] = paramsPtr->constants.RTBYF * Eigen::log(varsPtr->Ki.tail(B).array() / varsPtr->Ki.head(B).array());
};

void calculateEpNa(allParameters* paramsPtr, allVariables* varsPtr) {
	const auto B = paramsPtr->fiber.B;
	varsPtr->EpNa[1] = paramsPtr->constants.RTBYF * Eigen::log(varsPtr->Nap.tail(B).array() / varsPtr->Nap.head(B).array());
};

void calculateEpK(allParameters* paramsPtr, allVariables* varsPtr) {
	const auto B = paramsPtr->fiber.B;
	varsPtr->EpK[1] = paramsPtr->constants.RTBYF * Eigen::log(varsPtr->Kp.tail(B).array() / varsPtr->Kp.head(B).array());
};

void calculateEbNa(allParameters* paramsPtr, allVariables* varsPtr) {
	varsPtr->EbNa[1] = paramsPtr->constants.RTBYF * Eigen::log(varsPtr->Nas.array() / varsPtr->Nap.array());
}

void calculateEbK(allParameters* paramsPtr, allVariables* varsPtr) {
	varsPtr->EbK[1] = paramsPtr->constants.RTBYF * Eigen::log(varsPtr->Ks.array() / varsPtr->Kp.array());
}

void calculateEsNa(allParameters* paramsPtr, allVariables* varsPtr)
{
	const auto B = paramsPtr->fiber.B;
	varsPtr->EsNa[1] = paramsPtr->constants.RTBYF * Eigen::log(varsPtr->Nas.tail(B).array() / varsPtr->Nas.head(B).array());
}

void calculateEsK(allParameters* paramsPtr, allVariables* varsPtr)
{
	const auto B = paramsPtr->fiber.B;
	varsPtr->EsK[1] = paramsPtr->constants.RTBYF * Eigen::log(varsPtr->Ks.tail(B).array() / varsPtr->Ks.head(B).array());
}

/* Resistances */
void calculateGiNa(allParameters* paramsPtr, allVariables* varsPtr) {
	if ( paramsPtr->opts.enableVariableConductance ) {
		for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
			varsPtr->rhoiNa[ i ] = paramsPtr->constants.XNa / varsPtr->Nai[ i ];
		}
	}

	if (paramsPtr->opts.enableGipeNa) {
		if (paramsPtr->fiber.fiberType.compare("A") == 0) {
			for (int i = 0; i < paramsPtr->fiber.B; i++) {
				varsPtr->GiNa[1][i] = 2 / (
					varsPtr->rhoiNa[i] * paramsPtr->fiber.ww[i] / paramsPtr->fiber.Ai[i] 
					+ varsPtr->rhoiNa[i + 1] * paramsPtr->fiber.ww[i + 1] / paramsPtr->fiber.Ai[i + 1]
				);
			}
		}
		else if (paramsPtr->fiber.fiberType.compare("C") == 0) {
			for (int i = 0; i < paramsPtr->fiber.B; i++) {
				varsPtr->GiNa[1][i] = 2 / ((varsPtr->rhoiNa[i] + varsPtr->rhoiNa[i + 1]) * paramsPtr->fiber.w[CC] / paramsPtr->fiber.Ai[i]);
			}
		}
	}
	else {
		for (int i = 0; i < paramsPtr->fiber.B; i++) {
			varsPtr->GiNa[1][i] = 0;
		}
	}
};

void calculateGiK(allParameters* paramsPtr, allVariables* varsPtr) {
	if ( paramsPtr->opts.enableVariableConductance ) {
		for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
			varsPtr->rhoiK[ i ] = paramsPtr->constants.XK / varsPtr->Ki[ i ];
		}
	}

	if (paramsPtr->opts.enableGipeK) {
		if (paramsPtr->fiber.fiberType == "A") {
			for (int i = 0; i < paramsPtr->fiber.B; i++) {
				varsPtr->GiK[1][i] = 2 / (varsPtr->rhoiK[i] * paramsPtr->fiber.ww[i] / paramsPtr->fiber.Ai[i] + varsPtr->rhoiK[i + 1] * paramsPtr->fiber.ww[i + 1] / paramsPtr->fiber.Ai[i + 1]);
			}
		}
		else if (paramsPtr->fiber.fiberType == "C") {
			for (int i = 0; i < paramsPtr->fiber.B; i++) {
				varsPtr->GiK[1][i] = 2 / ((varsPtr->rhoiK[i] + varsPtr->rhoiK[i + 1]) * paramsPtr->fiber.w[CC] / paramsPtr->fiber.Ai[CC]);
			}
		}
	}
	else {
		for (int i = 0; i < paramsPtr->fiber.B; i++) {
			varsPtr->GiK[1][i] = 0;
		}
	}
};

void calculateGpNa(allParameters* paramsPtr, allVariables* varsPtr) {
	if ( paramsPtr->opts.enableVariableConductance ) {
		for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
			varsPtr->rhopNa[ i ] = paramsPtr->constants.XNa / varsPtr->Nap[ i ];
		}
	}

	if (paramsPtr->opts.enableGipeNa) {
		if (paramsPtr->fiber.fiberType.compare("A") == 0) {
			std::vector<double> halfRpNa(paramsPtr->fiber.C, 0);
			for (int i = 0; i < paramsPtr->fiber.C; i++) {
				halfRpNa[i] = varsPtr->rhopNa[i] * paramsPtr->fiber.ww[i] / 2 / paramsPtr->fiber.Ap[i];
			}

			for (int i = 0; i < paramsPtr->fiber.B; i++) {
				varsPtr->GpNa[1][i] = 1 / (halfRpNa[i] + halfRpNa[i + 1]);
			}

		}
		else if (paramsPtr->fiber.fiberType == "C") {

			for (int i = 0; i < paramsPtr->fiber.B; i++) {
				varsPtr->GpNa[1][i] = 2 / ((varsPtr->rhopNa[i] + varsPtr->rhopNa[i + 1]) * paramsPtr->fiber.w[CC] / paramsPtr->fiber.Ap[i]);
			}
		}
	}
	else {
		for (int i = 0; i < paramsPtr->fiber.B; i++) {
			varsPtr->GpNa[1][i] = 0;
		}
	}
};

void calculateGpK(allParameters* paramsPtr, allVariables* varsPtr) {

	const auto B = paramsPtr->fiber.B;

	if ( paramsPtr->opts.enableVariableConductance ) {
		varsPtr->rhopK = paramsPtr->constants.XK / varsPtr->Kp.array();
	}

	if (paramsPtr->opts.enableGipeK) {
		if (paramsPtr->fiber.fiberType == "A") {
			Eigen::VectorXd halfRpK = varsPtr->rhopK.array() * paramsPtr->fiber.ww.array() / 2 / paramsPtr->fiber.Ap.array();
			varsPtr->GpK[1] = 1 / (halfRpK.head(B) + halfRpK.tail(B)).array();
		}
		else if (paramsPtr->fiber.fiberType == "C") {
			varsPtr->GpK[1] = 2 / ((varsPtr->rhopK.head(B) + varsPtr->rhopK.tail(B)).array() * paramsPtr->fiber.w[CC] / paramsPtr->fiber.Ap.head(B).array());
		}
	} 
	else {
		varsPtr->GpK[1].setConstant(B, 0);
	}
}

void calculateGsNa(allParameters* paramsPtr, allVariables* varsPtr)
{
	const auto B = paramsPtr->fiber.B;

	if (paramsPtr->opts.enableVariableConductance)
	{
		varsPtr->rhosNa = paramsPtr->constants.XNa / varsPtr->Nas.array();
	}

	if (paramsPtr->opts.enableGipeNa)
	{
		if (paramsPtr->fiber.fiberType == "A")
		{
			Eigen::VectorXd halfRsNa = varsPtr->rhosNa.array() * paramsPtr->fiber.ww.array() / 2 / paramsPtr->fiber.As.array();
			varsPtr->GsNa[1] = 1 / (halfRsNa.head(B) + halfRsNa.tail(B)).array();
		}
		else if (paramsPtr->fiber.fiberType == "C")
		{
			varsPtr->GsNa[1] = 2 / ((varsPtr->rhosNa.head(B) + varsPtr->rhosNa.tail(B)).array() * paramsPtr->fiber.w[CC] / paramsPtr->fiber.As.array());
		}
	}
	else
	{
		varsPtr->GsNa[1].setConstant(B, 0);
	}
}

void calculateGsK(allParameters* paramsPtr, allVariables* varsPtr)
{
	const auto B = paramsPtr->fiber.B;

	if (paramsPtr->opts.enableVariableConductance)
	{
		varsPtr->rhosK = paramsPtr->constants.XK / varsPtr->Ks.array();
	}

	if (paramsPtr->opts.enableGipeK)
	{
		if (paramsPtr->fiber.fiberType == "A")
		{
			Eigen::VectorXd halfRsK = varsPtr->rhosK.array() * paramsPtr->fiber.ww.array() / 2 / paramsPtr->fiber.As.array();
			varsPtr->GsK[1] = 1 / (halfRsK.head(B) + halfRsK.tail(B)).array();
		}
		else if (paramsPtr->fiber.fiberType == "C")
		{
			varsPtr->GsK[1] = 2 / ((varsPtr->rhosK.head(B) + varsPtr->rhosK.tail(B)).array() * paramsPtr->fiber.w[CC] / paramsPtr->fiber.As.array());
		}
	}
	else
	{
		varsPtr->GsK[1].setConstant(B, 0);
	}
}

/* Potentials */
template <typename SolverT>
SolverStats solveCrankNicolsonMethod(allParameters* paramsPtr, SolverT &solver, allVariables* varsPtr) {
	int K = paramsPtr->fiber.C;

	// For vars with two indicies, the first index is j where [0][...] = j and [1][...] = j+1;
	// and the second is k where [...][0] is the first k index and [...][K-1] is the last index.

	Eigen::SparseMatrix<double> mat(2 * K, 2 * K);
	mat.reserve(Eigen::VectorXi::Constant(2 * K, 4));

	const auto& GiNa = varsPtr->GiNa[1];
	const auto& GiK = varsPtr->GiK[1];
	const auto& GpNa = varsPtr->GpNa[1];
	const auto& GpK = varsPtr->GpK[1];
	const auto& GmNa = varsPtr->GmNa[1];
	const auto& GmK = varsPtr->GmK[1];
	const auto& GbNa = paramsPtr->fiber.GbNa;
	const auto& GbK = paramsPtr->fiber.GbK;
	// const auto& Cm = paramsPtr->fiber.Cm;
	// const auto& Cb = paramsPtr->fiber.Cb;

	const Eigen::VectorXd Gi = GiNa + GiK;
	const Eigen::VectorXd Gp = GpNa + GpK;
	const Eigen::VectorXd Gm = GmNa + GmK;
	const Eigen::VectorXd Gm0 = varsPtr->GmNa[0] + varsPtr->GmK[0];
	const Eigen::VectorXd Gb = GbNa + GbK;

	double a;
	for (int k = 1; k < K; k++) {
		a = -Gi[k - 1];
		mat.insert(k, k-1) = a;
	}

	double b = Gi[0] + Gm[0] + paramsPtr->fiber.twoCmOverdt[0];
	mat.insert(0, 0) = b;
	for (int k = 1; k < K - 1; k++) {
		b = Gi[k - 1] + Gi[k] + paramsPtr->fiber.twoCmOverdt[k];
		b += Gm[k];
		mat.insert(k, k) = b;
	}
	b = Gi[K - 2] + Gm[K - 1] + paramsPtr->fiber.twoCmOverdt[K - 1];
	mat.insert(K - 1, K - 1) = b;

	double c;
	for (int k = 0; k < K - 1; k++) {
		c = -Gi[k];
		mat.insert(k, k + 1) = c;
	}

	double alpha;
	for (int k = 1; k < K; k++) {
		alpha = -Gp[k - 1];
		mat.insert(K + k, K + k - 1) = alpha;
	}

	double beta = Gm[0] + Gp[0] + paramsPtr->fiber.twoCmOverdt[0] + Gb[0] + paramsPtr->fiber.twoCbOverdt[0];
	mat.insert(K, K) = beta;
	for (int k = 1; k < K - 1; k++) {
		beta = Gp[k-1] + Gp[k] + paramsPtr->fiber.twoCmOverdt[k] + Gb[k] + paramsPtr->fiber.twoCbOverdt[k];
		beta += Gm[k];
		mat.insert(K+k, K+k) = beta;
	}
	beta = Gm[K - 1] + Gp[K - 2] + paramsPtr->fiber.twoCmOverdt[K - 1] + Gb[K - 1] + paramsPtr->fiber.twoCbOverdt[K - 1];
	mat.insert(2 * K - 1, 2 * K - 1) = beta;

	double kappa;
	for (int k = 0; k < K - 1; k++) {
		kappa = -Gp[k];
		mat.insert(K+k, K+k + 1) = kappa;
	}

	// g and gamma are the same
	for (int k = 0; k < K; k++) {
		mat.insert(k, K + k) = -paramsPtr->fiber.twoCmOverdt[k] - Gm[k];
		mat.insert(K + k, k) = -paramsPtr->fiber.twoCmOverdt[k] - Gm[k];
	}

	mat.makeCompressed();

	Eigen::VectorXd r(2 * K), output(2 * K);

	double addIinj = 0;
	if (paramsPtr->injstim.c == 0) {
		addIinj = varsPtr->Iinj[0] + varsPtr->Iinj[1];
	}

	r(0) =
		- (varsPtr->GiNa[0][0] + varsPtr->GiK[0][0] - paramsPtr->fiber.twoCmOverdt[0]) * varsPtr->Vi[0][0]
		+ (varsPtr->GiNa[0][0] + varsPtr->GiK[0][0]) * varsPtr->Vi[0][1]
		- paramsPtr->fiber.twoCmOverdt[0] * varsPtr->Vp[0][0]
		+ varsPtr->GiNa[0][0] * varsPtr->EiNa[0][0] + varsPtr->GiK[0][0] * varsPtr->EiK[0][0]
		+ varsPtr->GiNa[1][0] * varsPtr->EiNa[1][0] + varsPtr->GiK[1][0] * varsPtr->EiK[1][0]
		+ varsPtr->GmNa[0][0] * varsPtr->EmNa[0][0] + varsPtr->GmK[0][0] * varsPtr->EmK[0][0]
		+ varsPtr->GmNa[1][0] * varsPtr->EmNa[1][0] + varsPtr->GmK[1][0] * varsPtr->EmK[1][0]
		- Gm0[0] * (varsPtr->Vi[0][0] - varsPtr->Vp[0][0])
		- varsPtr->PumpNa[0][0] - varsPtr->PumpK[0][0]
		- varsPtr->PumpNa[1][0] - varsPtr->PumpK[1][0]
		+ addIinj;


	r(K) = -(varsPtr->GpNa[0][0] + varsPtr->GpK[0][0] - paramsPtr->fiber.twoCmOverdt[0] + paramsPtr->fiber.GbNa[0] + paramsPtr->fiber.GbK[0] - paramsPtr->fiber.twoCbOverdt[0]) * varsPtr->Vp[0][0]
		+ (varsPtr->GpNa[0][0] + varsPtr->GpK[0][0]) * varsPtr->Vp[0][1]
		- paramsPtr->fiber.twoCmOverdt[0] * varsPtr->Vi[0][0]
		+ (paramsPtr->fiber.GbNa[0] + paramsPtr->fiber.GbK[0] - paramsPtr->fiber.twoCbOverdt[0]) * varsPtr->Ve[0][0]
		+ (paramsPtr->fiber.GbNa[0] + paramsPtr->fiber.GbK[0] + paramsPtr->fiber.twoCbOverdt[0]) * varsPtr->Ve[1][0]
		+ varsPtr->GpNa[0][0] * varsPtr->EpNa[0][0] + varsPtr->GpK[0][0] * varsPtr->EpK[0][0]
		+ varsPtr->GpNa[1][0] * varsPtr->EpNa[1][0] + varsPtr->GpK[1][0] * varsPtr->EpK[1][0]
		+ paramsPtr->fiber.GbNa[0] * (varsPtr->EbNa[0][0] + varsPtr->EbNa[1][0])
		+ paramsPtr->fiber.GbK[0] * (varsPtr->EbK[0][0] + varsPtr->EbK[1][0])
		- varsPtr->GmNa[0][0] * varsPtr->EmNa[0][0] - varsPtr->GmK[0][0] * varsPtr->EmK[0][0]
		- varsPtr->GmNa[1][0] * varsPtr->EmNa[1][0] - varsPtr->GmK[1][0] * varsPtr->EmK[1][0]
		+ Gm0[0] * (varsPtr->Vi[0][0] - varsPtr->Vp[0][0])
		+ varsPtr->PumpNa[0][0] + varsPtr->PumpK[0][0]
		+ varsPtr->PumpNa[1][0] + varsPtr->PumpK[1][0];

	for (int k = 1; k < K-1; k++) {

		addIinj = 0;
		if (k == paramsPtr->injstim.c) {
			addIinj = varsPtr->Iinj[0] + varsPtr->Iinj[1];
		}

		r(k) = (varsPtr->GiNa[0][k - 1] + varsPtr->GiK[0][k - 1]) * varsPtr->Vi[0][k - 1]
			- (varsPtr->GiNa[0][k - 1] + varsPtr->GiK[0][k - 1] + varsPtr->GiNa[0][k] + varsPtr->GiK[0][k] - paramsPtr->fiber.twoCmOverdt[k]) * varsPtr->Vi[0][k]
			+ (varsPtr->GiNa[0][k] + varsPtr->GiK[0][k]) * varsPtr->Vi[0][k + 1]
			- paramsPtr->fiber.twoCmOverdt[k] * varsPtr->Vp[0][k]
			- varsPtr->GiNa[0][k - 1] * varsPtr->EiNa[0][k - 1] - varsPtr->GiK[0][k - 1] * varsPtr->EiK[0][k - 1]
			+ varsPtr->GiNa[0][k] * varsPtr->EiNa[0][k] + varsPtr->GiK[0][k] * varsPtr->EiK[0][k]
			- varsPtr->GiNa[1][k - 1] * varsPtr->EiNa[1][k - 1] - varsPtr->GiK[1][k - 1] * varsPtr->EiK[1][k - 1]
			+ varsPtr->GiNa[1][k] * varsPtr->EiNa[1][k] + varsPtr->GiK[1][k] * varsPtr->EiK[1][k]
			+ varsPtr->GmNa[0][k] * varsPtr->EmNa[0][k] + varsPtr->GmK[0][k] * varsPtr->EmK[0][k]
			+ varsPtr->GmNa[1][k] * varsPtr->EmNa[1][k] + varsPtr->GmK[1][k] * varsPtr->EmK[1][k]
			- Gm0[k] * (varsPtr->Vi[0][k] - varsPtr->Vp[0][k])
			- varsPtr->PumpNa[0][k] - varsPtr->PumpK[0][k]
			- varsPtr->PumpNa[1][k] - varsPtr->PumpK[1][k]
			+ addIinj;

		r(K + k) = (varsPtr->GpNa[0][k - 1] + varsPtr->GpK[0][k - 1]) * varsPtr->Vp[0][k - 1]
			- (varsPtr->GpNa[0][k - 1] + varsPtr->GpK[0][k - 1] + varsPtr->GpNa[0][k] + varsPtr->GpK[0][k] - paramsPtr->fiber.twoCmOverdt[k] + paramsPtr->fiber.GbNa[k] + paramsPtr->fiber.GbK[k] - paramsPtr->fiber.twoCbOverdt[k]) * varsPtr->Vp[0][k]
			+ (varsPtr->GpNa[0][k] + varsPtr->GpK[0][k]) * varsPtr->Vp[0][k + 1]
			- paramsPtr->fiber.twoCmOverdt[k] * varsPtr->Vi[0][k]
			+ (paramsPtr->fiber.GbNa[k] + paramsPtr->fiber.GbK[k] - paramsPtr->fiber.twoCbOverdt[k]) * varsPtr->Ve[0][k]
			+ (paramsPtr->fiber.GbNa[k] + paramsPtr->fiber.GbK[k] + paramsPtr->fiber.twoCbOverdt[k]) * varsPtr->Ve[1][k]
			- varsPtr->GpNa[0][k - 1] * varsPtr->EpNa[0][k - 1] - varsPtr->GpK[0][k - 1] * varsPtr->EpK[0][k - 1]
			+ varsPtr->GpNa[0][k] * varsPtr->EpNa[0][k] + varsPtr->GpK[0][k] * varsPtr->EpK[0][k]
			- varsPtr->GpNa[1][k - 1] * varsPtr->EpNa[1][k - 1] - varsPtr->GpK[1][k - 1] * varsPtr->EpK[1][k - 1]
			+ varsPtr->GpNa[1][k] * varsPtr->EpNa[1][k] + varsPtr->GpK[1][k] * varsPtr->EpK[1][k]
			+ paramsPtr->fiber.GbNa[k] * (varsPtr->EbNa[0][k] + varsPtr->EbNa[1][k]) + paramsPtr->fiber.GbK[k] * (varsPtr->EbK[0][k] + varsPtr->EbK[1][k])
			- varsPtr->GmNa[0][k] * varsPtr->EmNa[0][k] - varsPtr->GmK[0][k] * varsPtr->EmK[0][k]
			- varsPtr->GmNa[1][k] * varsPtr->EmNa[1][k] - varsPtr->GmK[1][k] * varsPtr->EmK[1][k]
			+ Gm0[k] * (varsPtr->Vi[0][k] - varsPtr->Vp[0][k])
			+ varsPtr->PumpNa[0][k] + varsPtr->PumpK[0][k]
			+ varsPtr->PumpNa[1][k] + varsPtr->PumpK[1][k];
	}

	addIinj = 0;
	if (paramsPtr->injstim.c == K-1) {
		addIinj = varsPtr->Iinj[0] + varsPtr->Iinj[1];
	}

	r(K - 1) = (varsPtr->GiNa[0][K - 2] + varsPtr->GiK[0][K - 2]) * varsPtr->Vi[0][K - 2]
		- (varsPtr->GiNa[0][K - 2] + varsPtr->GiK[0][K - 2] - paramsPtr->fiber.twoCmOverdt[K - 1]) * varsPtr->Vi[0][K - 1]
		- paramsPtr->fiber.twoCmOverdt[K - 1] * varsPtr->Vp[0][K - 1]
		- varsPtr->GiNa[0][K - 2] * varsPtr->EiNa[0][K - 2] - varsPtr->GiK[0][K - 2] * varsPtr->EiK[0][K - 2]
		- varsPtr->GiNa[1][K - 2] * varsPtr->EiNa[1][K - 2] - varsPtr->GiK[1][K - 2] * varsPtr->EiK[1][K - 2]
		+ varsPtr->GmNa[0][K - 1] * varsPtr->EmNa[0][K - 1] + varsPtr->GmK[0][K - 1] * varsPtr->EmK[0][K - 1]
		+ varsPtr->GmNa[1][K - 1] * varsPtr->EmNa[1][K - 1] + varsPtr->GmK[1][K - 1] * varsPtr->EmK[1][K - 1]
		- Gm0[K - 1] * (varsPtr->Vi[0][K - 1] - varsPtr->Vp[0][K - 1])
		- varsPtr->PumpNa[0][K - 1] - varsPtr->PumpK[0][K - 1]
		- varsPtr->PumpNa[1][K - 1] - varsPtr->PumpK[1][K - 1]
		+ addIinj;

	r(2 * K - 1) = (varsPtr->GpNa[0][K - 2] + varsPtr->GpK[0][K - 2]) * varsPtr->Vp[0][K - 2]
		- (varsPtr->GpNa[0][K - 2] + varsPtr->GpK[0][K - 2] - paramsPtr->fiber.twoCmOverdt[K - 1]
		+ paramsPtr->fiber.GbNa[K - 1] + paramsPtr->fiber.GbK[K - 1] - paramsPtr->fiber.twoCbOverdt[K - 1]) * varsPtr->Vp[0][K-1]
		- paramsPtr->fiber.twoCmOverdt[K - 1] * varsPtr->Vi[0][K - 1]
		+ (paramsPtr->fiber.GbNa[K - 1] + paramsPtr->fiber.GbK[K - 1] - paramsPtr->fiber.twoCbOverdt[K - 1]) * varsPtr->Ve[0][K - 1]
		+ (paramsPtr->fiber.GbNa[K - 1] + paramsPtr->fiber.GbK[K - 1] + paramsPtr->fiber.twoCbOverdt[K - 1]) * varsPtr->Ve[1][K - 1]
		- varsPtr->GpNa[0][K - 2] * varsPtr->EpNa[0][K - 2] - varsPtr->GpK[0][K - 2] * varsPtr->EpK[0][K - 2]
		- varsPtr->GpNa[1][K - 2] * varsPtr->EpNa[1][K - 2] - varsPtr->GpK[1][K - 2] * varsPtr->EpK[1][K - 2]
		+ paramsPtr->fiber.GbNa[K - 1] * (varsPtr->EbNa[0][K - 1] + varsPtr->EbNa[1][K - 1])
		+ paramsPtr->fiber.GbK[K - 1] * (varsPtr->EbK[0][K - 1] + varsPtr->EbK[1][K - 1])
		- varsPtr->GmNa[0][K - 1] * varsPtr->EmNa[0][K - 1] - varsPtr->GmK[0][K - 1] * varsPtr->EmK[0][K - 1]
		- varsPtr->GmNa[1][K - 1] * varsPtr->EmNa[1][K - 1] - varsPtr->GmK[1][K - 1] * varsPtr->EmK[1][K - 1]
		+ Gm0[K - 1] * (varsPtr->Vi[0][K - 1] - varsPtr->Vp[0][K - 1])
		+ varsPtr->PumpNa[0][K - 1] + varsPtr->PumpK[0][K - 1]
		+ varsPtr->PumpNa[1][K - 1] + varsPtr->PumpK[1][K - 1];


	static bool analyzed = false;
	if ( !analyzed ) {
		analyzed = true;

		solver.analyzePattern(mat);
		solver.factorize(mat);
		spdlog::info("Factor result: {}", static_cast<int>(solver.info()));
		Eigen::saveMarket(mat, "A.mtx");
	}

	SolverStats stats = solveLinearSystem(solver, mat, r, output);
	if (!stats.success) {
		H5::H5File mat_file("failed_matrix.h5", H5F_ACC_TRUNC);
		hsize_t dims[ 2 ] = { static_cast<hsize_t>(mat.rows()), static_cast<hsize_t>(mat.cols()) };
		H5::DataSpace space(2, dims);
		H5::DataSet dset = mat_file.createDataSet("/matrix", H5::PredType::NATIVE_DOUBLE, space);
		dset.write(mat.toDense().data(), H5::PredType::NATIVE_DOUBLE);
		dset.close();
		space.close();
		mat_file.close();

		return stats;
	}

	for (int k = 0; k < K; k++) {
		varsPtr->Vi[1][k] = output(k);
		varsPtr->Vp[1][k] = output(K + k);
	}

	return stats;
}

void calculateVm(allParameters* paramsPtr, allVariables* varsPtr) {
	varsPtr->V[1] = varsPtr->Vi[1] - varsPtr->Vp[1];
};

/* Currents */
void calculateIi(allParameters* paramsPtr, allVariables* varsPtr) {

	const auto B = paramsPtr->fiber.B;
	const auto dVi = varsPtr->Vi[1].head(B) - varsPtr->Vi[1].tail(B);

	varsPtr->IiNa_[1] = varsPtr->GiNa[1].array() * (dVi - varsPtr->EiNa[1]).array();
	varsPtr->IiK_[1] = varsPtr->GiK[1].array() * (dVi - varsPtr->EiK[1]).array();
};

void calculateIp(allParameters* paramsPtr, allVariables* varsPtr) {

	const auto B = paramsPtr->fiber.B;
	const auto dVp = varsPtr->Vp[1].head(B) - varsPtr->Vp[1].tail(B);

	varsPtr->IpNa_[1] = varsPtr->GpNa[1].array() * (dVp - varsPtr->EpNa[1]).array();
	varsPtr->IpK_[1] = varsPtr->GpK[1].array() * (dVp - varsPtr->EpK[1]).array();
};

void calculateIb(allParameters* paramsPtr, allVariables* varsPtr) {

	varsPtr->IbNa_[1] = paramsPtr->fiber.GbNa.array() * (varsPtr->Vp[1] - varsPtr->EbNa[1] - varsPtr->Ve[1]).array();
	varsPtr->IbK_[1] = paramsPtr->fiber.GbK.array() * (varsPtr->Vp[1] - varsPtr->EbK[1] - varsPtr->Ve[1]).array();

}

void calculateIs(allParameters* paramsPtr, allVariables* varsPtr)
{
	const auto B = paramsPtr->fiber.B;
	const auto dVe = varsPtr->Ve[1].head(B) - varsPtr->Ve[1].tail(B);

	varsPtr->IsNa_[1] = varsPtr->GsNa[1].array() * (dVe - varsPtr->EsNa[1]).array();
	varsPtr->IsK_[1] = varsPtr->GsK[1].array() * (dVe - varsPtr->EsK[1]).array();
}

void calculateIm(allParameters* paramsPtr, allVariables* varsPtr)
{
	const Eigen::VectorXd IChNa = varsPtr->GmNa[1].array() * (varsPtr->V[1] - varsPtr->EmNa[1]).array();
	const Eigen::VectorXd IChK = varsPtr->GmK[1].array() * (varsPtr->V[1] - varsPtr->EmK[1]).array();

	varsPtr->ImNa_[1] = varsPtr->PumpNa[1] + IChNa;
	varsPtr->ImK_[1] = varsPtr->PumpK[1] + IChK;
}

void calculateDerivedValues(allParameters* paramsPtr, allVariables* varsPtr)
{
	double dCNa_dt = 0;
	double dCK_dt = 0;

	varsPtr->ImNa_Net = 0;
	varsPtr->ImK_Net = 0;
	varsPtr->IbNa_Net = 0;
	varsPtr->IbK_Net = 0;
	varsPtr->Na_Net = 0;
	varsPtr->K_Net = 0;

	for (int i = 0; i < paramsPtr->fiber.C; i++)
	{
		dCNa_dt += varsPtr->IbNa_[1][i];	// Already scaled based on membrane area
		dCK_dt += varsPtr->IbK_[1][i];		// Already scaled based on membrane area

		varsPtr->ImNa_Net += varsPtr->ImNa_[1][i];
		varsPtr->ImK_Net += varsPtr->ImK_[1][i];
		varsPtr->IbNa_Net += varsPtr->IbNa_[1][i];
		varsPtr->IbK_Net += varsPtr->IbK_[1][i];
		varsPtr->Na_Net += varsPtr->Nai[i] * paramsPtr->fiber.voli[i];
		varsPtr->Na_Net += varsPtr->Nap[i] * paramsPtr->fiber.volp[i];
		varsPtr->K_Net += varsPtr->Ki[i] * paramsPtr->fiber.voli[i];
		varsPtr->K_Net += varsPtr->Kp[i] * paramsPtr->fiber.volp[i];

		if (paramsPtr->opts.enableDiffShell)
		{
			varsPtr->Na_Net += varsPtr->Nas[i] * paramsPtr->fiber.vols[i];
			varsPtr->K_Net += varsPtr->Ks[i] * paramsPtr->fiber.vols[i];
		}
	}

	varsPtr->CbNa += dCNa_dt * paramsPtr->t.dt;
	varsPtr->CbK += dCK_dt * paramsPtr->t.dt;
}

template SolverStats modelTimeStep<SparseLUSolver>(double t, allParameters* paramsPtr, SparseLUSolver& solver, allVariables* varsPtr, std::vector<Stimulation>& stims, std::unique_ptr<APInjection>& ap_inj);
template SolverStats solveCrankNicolsonMethod<SparseLUSolver>(allParameters* paramsPtr, SparseLUSolver& solver, allVariables* varsPtr);

template SolverStats modelTimeStep<GMRESSolver>(double t, allParameters* paramsPtr, GMRESSolver& solver, allVariables* varsPtr, std::vector<Stimulation>& stims, std::unique_ptr<APInjection>& ap_inj);
template SolverStats solveCrankNicolsonMethod<GMRESSolver>(allParameters* paramsPtr, GMRESSolver& solver, allVariables* varsPtr);

template SolverStats modelTimeStep<BiCSolver>(double t, allParameters* paramsPtr, BiCSolver& solver, allVariables* varsPtr, std::vector<Stimulation>& stims, std::unique_ptr<APInjection>& ap_inj);
template SolverStats solveCrankNicolsonMethod<BiCSolver>(allParameters* paramsPtr, BiCSolver& solver, allVariables* varsPtr);
