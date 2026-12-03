/* Fiber Modeling
File: definitions.h
Author: Grace Foxworthy
*/

#pragma once

/* Include Statements */
#include <cmath>
#include <vector>
#include <string>

#include <eigen3/Eigen/SparseCore>
#include <eigen3/Eigen/SparseLU>
#include <eigen3/unsupported/Eigen/IterativeSolvers>

#include <cereal/archives/json.hpp>
#include <cereal/types/vector.hpp>

#include "IonChannels/BELLINGER.h"
#include "IonChannels/MIRZ.h"
#include "IonChannels/MCINTYRE.h"
#include "IonChannels/MRG02.h"
#include "IonChannels/TIGER.h"
#include "IonChannels/Leak.h"

namespace Config
{
	struct ExperimentV1;
}

using SpMat = Eigen::SparseMatrix<double>;
using SparseLUSolver = Eigen::SparseLU<SpMat>;
using GMRESSolver = Eigen::GMRES<SpMat, Eigen::IncompleteLUT<double>>;
using BiCSolver = Eigen::BiCGSTAB<SpMat, Eigen::IncompleteLUT<double>>;

#define NUMTHREADS 8

#define IN 0 // A-Fiber Internode Compartment
#define JP 1 // A-Fiber Juxtaparanode Compartment
#define PN 2 // A-Fiber Paranode Compartment
#define NR 3 // A-Fiber Node of Ranvier Compartment
#define CC 0 // C-Fiber Compartment


/* Model Options */
struct modelOptions {
	bool inclConductanceChanges;
	bool inclMembraneNernstPotentialChanges;
	bool inclLongitudinalNernstPotentialsChanges;
	bool enableKV;
	bool enableNaV;
	bool enableKL;
	bool enableNaL;
	bool enablePumpK;
	bool enablePumpNa;
	bool enableGipeK;
	bool enableGipeNa;
	bool enableVariableConductance;

	bool enableDiffShell;
};

/* Time Properties */
struct timeProperties {
	double duration; // ms
	double dt; // Time step in ms
};

/* Universal Constants */
struct universalConstants {
	double PI;		// pi
	double TC;		// Temp in C
	double TK;		// Temp in K
	double R;		// Gas Constant in mJ/(K*mmol)
	double F;		// Faraday's Constant in C/mmol
	double RTBYF;	// RT/F Constant in mJ/C = mV
	double DNa;		// Sodium Diffusion Coefficient in cm^2/ms
	double DK;		// Potassium Diffusion Coefficient in cm^2/ms
	double rhoe;	// Extracellular Resistivity in kOhm*cm
	double minL;	// Minimum desired length of fiber in cm (actual will be multiple of dx)
	double XNa;		// Partial unit resistivity for longitudinal Na current (ohm * cm * mmol)
	double XK;		// Partial unit resistivity for longitudinal K current (ohm * cm * mmol)
};

/* Fiber Properties */
struct fiberProperties {
	std::string fiberType;

	double D;		// Fiber Diameter in cm
	double d[4];	// Axon Diameter in cm
	std::vector<double> d_JP;	// Axon Diameter of Variable-Sized Juxtaparanode Region Compartments in cm
	Eigen::VectorXd dd;		// DK: ???

	double d_shell;	// Diameter of the extracellular shell, cm

	double dx;		// Nodal Spacing in cm

	double W[4];	// Region Width in cm
	double w[4];	// Compartment Width in cm
	double wp_PN;	// "Width" or Length of Paranode Periaxonal Space Coil
	Eigen::VectorXd ww;		// Width of each compartment (cm); ww[i] === w[axonpat[i]]

	int c[4]; // Number of Compartments in Each Region
	int cn; // Number of Compartments in Node Repeat

	int N; // Number of Nodes
	int C; // Number of Compartments
	int B; // Number of Boundaries

	std::vector<int> axonpat;	// Identifies the segment type (NR, PN, JP, IN) for a given index
	std::vector<int> INidx;		// All the IN compartment indices
	std::vector<int> JPidx;		// All the JP compartment indices
	std::vector<int> PNidx;		// All the PN compartment indices
	std::vector<int> NRidx;		// All the NR compartment indices

	double X; // Fiber Length in cm

	std::vector<double> xN;		// X coordinate of each node
	std::vector<double> xC;		// X coordinate of each compartment

	Eigen::VectorXd Ai;		// Cross-sectional area of the intra-axonal space for each compartment (cm^2)
	Eigen::VectorXd voli;	// Volume of the intra-axonal space for each compartment, (cm^3)
	Eigen::VectorXd Am;	// Longitudinal surface area for each intra-axonal compartment
	Eigen::VectorXd Ap;		// Cross-sectional area of the peri-axonal space for each compartment
	Eigen::VectorXd volp;	// Volume of the peri-axonal space for each compartment
	Eigen::VectorXd Ab;	// External longitudinal surface area for each peri-axonal compartment
	Eigen::VectorXd As;	// Cross-sectional area of the diffusion shell
	Eigen::VectorXd vols;	// Volume of the shell around the fiber

	double cm; // Membrane Capacitance per Area in uF/cm^2
	double cb; // Barrier membrane capacitance per area, uF/cm^2

	Eigen::VectorXd Cm;		// Membrane capacitance of each intra-axonal compartment (intra-axonal || peri-axonal)
	Eigen::VectorXd Cb;		// Membrane capacitance of each peri-axonal compartment (peri-axonal || extra-cellular)
	Eigen::VectorXd twoCmOverdt;	// twoCmOverdt === 2 * Cm / dt
	Eigen::VectorXd twoCbOverdt;	// twoCbOverdt === 2 * Cb / dt

	double gb;	// Schwann Cbll (SC) membrane conductivity, mS/cm^2

	Eigen::VectorXd GbNa;	// SC sodium conductivity for each peri-axonal compartment, mS
	Eigen::VectorXd GbK;	// SC potassium conductivity for each peri-axonal compartment, mS

	double sp[4]; // Thickness of Periaxonal Space

	double nml; // Number of Myelin Lamellae
	double nmm; // Number of Myelin Membranes

	double Vr; // Resting Potential at Nodes/along C-fiber
	std::vector<double> V0; // Resting Potential along axon

	// double Nae;
	double Nas0; // External Sodium Concentration in mM = mmol/L = umol/mL
	double Nap0; // Steady-state Sodium Periaxonal Concentration in mM = mmol/L = umol/mL
	double Nai0; // Steady-state Sodium Intra-axonal Concentration in mM = mmol/L = umol/mL
	// double Ke;
	double Ks0; // External Potassium Concentration in mM = mmol/L = umol/mL
	double Kp0; // Steady-state Potassium Periaxonal Concentration in mM = mmol/L = umol/mL
	double Ki0; // Steady-state Potassium Intra-axonal Concentration in mM = mmol/L = umol/mL
	double EmNa0; // Steady-state Membrane Nernst Potential for Sodium in mV
	double EmK0; // Steady-state Membrane Nernst Potential for Potassium in mV

	template<class Archive>
	void serialize(Archive& archive)
	{
		archive(CEREAL_NVP(axonpat), CEREAL_NVP(xC));
	}
};

/* Ion Channel Properties */
struct channelProperties {

	struct Q10 {
		double Nav1x6m = 1;
		double Nav1x6h = 1;
		double Nav1x7 = 1;
		double Nav1x8 = 1;
		double Nav1x9 = 1;
		double Nap = 1;
		double Kdr = 1;
		double Kfast = 1;
		double KM = 1;
		double KA = 1;
		double KNa = 1;
		double HCN = 1;
		double Kslow = 1;
		double pump = 1;
	} Q10; // Temperature Scale Factor
};

/* Injected Stimulation Parameters */
struct injstimParams {
	int c; 		// Compartment in Which Current is Injected (determined by x)
	double amp; // Electrode Current Amplitude in uA/cm^2
};

/* All Parameters */
struct allParameters {
	int trialid;
	int protocol;

	std::map<std::string, float> ablate;

	modelOptions opts;
	timeProperties t;
	universalConstants constants;
	fiberProperties fiber;
	channelProperties channels;
	injstimParams injstim;
};

allParameters defineModelParameters(const Config::ExperimentV1& exp);

struct IonChannels {

	LeakVars leak;
	MIRZ::AllVars mirz;
	MCINTYRE::AllVars mc;
	MRG02::AllVars mrg;
	TIGER::AllVars tiger;
	BELLINGER::AllVars bell;
};

/* Time-Dependent State Variables */
struct allVariables {
	int tidx = 0;		// Time Step Index

	// Boundary Conditions
	std::array<Eigen::VectorXd, 2> Ve;	// Extracellular voltage, derived from the stimulation protocol
	std::array<double, 2> Iinj = { 0, 0 };	// Current injected to trigger an AP

	// Crank-Nicolson State Variables
	std::array<Eigen::VectorXd, 2> Vi;	// Intra-axonal voltage, referenced to a distant ground
	std::array<Eigen::VectorXd, 2> Vp;	// Peri-axonal voltage, referenced to a distant ground

	// Staggered State Variables (t - dt/2 -> t + dt/2)
	std::array<Eigen::VectorXd, 2> GmNa;	// Explicit membrane conductance (mS)
	std::array<Eigen::VectorXd, 2> GmK;	// Explicit membrane conductance (mS)
	std::array<Eigen::VectorXd, 2> PumpNa;
	std::array<Eigen::VectorXd, 2> PumpK;

	Eigen::VectorXd Nai;	// Intra-axonal sodium concentration, mM = mmol/L = umol/mL
	Eigen::VectorXd Nap;	// Peri-axonal sodium concentration, mM = mmol/L = umol/mL
	Eigen::VectorXd Nas;
	Eigen::VectorXd Ki;		// Intra-axonal potassium concentration, mM = mmol/L = umol/mL
	Eigen::VectorXd Kp;		// Peri-axonal potassium concentration, mM = mmol/L = umol/mL
	Eigen::VectorXd Ks;

	// Derived values
	std::array<Eigen::VectorXd, 2> V;		// Membrane voltage. A derived value, V === (Vp - Vi)

	std::array<Eigen::VectorXd, 2> ImNa_;	// Implicitly derived membrane currents (uA)
	std::array<Eigen::VectorXd, 2> ImK_;	// Implicitly derived membrane currents (uA)
	std::array<Eigen::VectorXd, 2> IbNa_;	// Implicitly derived membrane currents (uA)
	std::array<Eigen::VectorXd, 2> IbK_;	// Implicitly derived membrane currents (uA)

	std::array<Eigen::VectorXd, 2> IiNa_;	// Implicitly derived longitudinal currents (uA)
	std::array<Eigen::VectorXd, 2> IiK_;	// Implicitly derived longitudinal currents (uA)
	std::array<Eigen::VectorXd, 2> IpNa_;	// Implicitly derived longitudinal currents (uA)
	std::array<Eigen::VectorXd, 2> IpK_;	// Implicitly derived longitudinal currents (uA)
	std::array<Eigen::VectorXd, 2> IsNa_;
	std::array<Eigen::VectorXd, 2> IsK_;

	std::array<Eigen::VectorXd, 2> EiNa;	// Sodium nernst potential between neighboring intra-axonal compartments (driving force of longitudinal currents)
	std::array<Eigen::VectorXd, 2> EmNa;	// Sodium nernst potential across the axon membrane, between the peri-axonal and intra-axonal space
	std::array<Eigen::VectorXd, 2> EpNa;	// Sodium nernst potential between neighboring peri-axonal compartments (driving force of longitudinal currents)
	std::array<Eigen::VectorXd, 2> EbNa;	// Sodium nernst potential across the myelin, between the extra-cellular (fixed) and peri-axonal space
	std::array<Eigen::VectorXd, 2> EsNa;
	std::array<Eigen::VectorXd, 2> EiK;
	std::array<Eigen::VectorXd, 2> EmK;
	std::array<Eigen::VectorXd, 2> EpK;
	std::array<Eigen::VectorXd, 2> EbK;
	std::array<Eigen::VectorXd, 2> EsK;

	Eigen::VectorXd rhoiNa;	// Instantaneous sodium longitudinal unit-resistivity in the intra-axonal space of each compartment (kOhm * cm)
	Eigen::VectorXd rhopNa;	// Instantaneous sodium longitudinal unit-resistivity in the peri-axonal space of each compartment (kOhm * cm)
	Eigen::VectorXd rhosNa;
	Eigen::VectorXd rhoiK; 	// Instantaneous potassium longitudinal unit-resistivity in the intra-axonal space of each compartment (kOhm * cm)
	Eigen::VectorXd rhopK; 	// Instantaneous potassium longitudinal unit-resistivity in the peri-axonal space of each compartment (kOhm * cm)
	Eigen::VectorXd rhosK;

	std::array<Eigen::VectorXd, 2> GiNa;	// True longitudinal conductance of sodium in the intra-axonal space, mS
	std::array<Eigen::VectorXd, 2> GpNa;	// True longitudinal conductance of sodium in the peri-axonal space, mS
	std::array<Eigen::VectorXd, 2> GsNa;
	std::array<Eigen::VectorXd, 2> GiK;   // True longitudinal conductance of potassium in the intra-axonal space, mS
	std::array<Eigen::VectorXd, 2> GpK;	// True longitudinal conductance of potassium in the peri-axonal space, mS
	std::array<Eigen::VectorXd, 2> GsK;

	IonChannels ionChannels;
	
	// Derived values
	double CbNa = 0;	// Integrated current (charge) that has crossed the membrane (has left the bath)
	double CbK = 0;
	double ImNa_Net = 0;
	double ImK_Net = 0;
	double IbNa_Net = 0;
	double IbK_Net = 0;
	double Na_Net = 0;
	double K_Net = 0;

	constexpr static auto serialize(auto& archive, auto& self)
	{
		return archive(
			self.tidx,
			self.Ve, self.Iinj,
			self.Vi, self.Vp,
			self.GmNa, self.GmK, self.PumpNa, self.PumpK,
			self.Nai, self.Nap, self.Nas, self.Ki, self.Kp, self.Ks,
			self.V,
			self.ImNa_, self.ImK_, self.IbNa_, self.IbK_,
			self.IiNa_, self.IiK_, self.IpNa_, self.IpK_, self.IsNa_, self.IsK_,
			self.EiNa, self.EmNa, self.EpNa, self.EbNa, self.EsNa,
			self.EiK, self.EmK, self.EpK, self.EbK, self.EsK,
			self.rhoiNa, self.rhopNa, self.rhosNa, self.rhoiK, self.rhopK, self.rhosK,
			self.GiNa, self.GpNa, self.GsNa, self.GiK, self.GpK, self.GsK,
			self.ionChannels,
			self.CbNa, self.CbK, self.ImNa_Net, self.ImK_Net,
			self.IbNa_Net, self.IbK_Net, self.Na_Net, self.K_Net
		);
	}
};

allVariables initializeNewVariables(allParameters params, const Config::ExperimentV1& exp);

