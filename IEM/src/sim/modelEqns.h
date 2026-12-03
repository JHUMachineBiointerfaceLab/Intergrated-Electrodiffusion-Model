/* Fiber Modeling
File: modelEqns.h
Author: Grace Foxworthy
*/

#pragma once

#include "APInjection.h"
#include "Stimulation.h"

struct SolverStats {
	bool success = false;
	double factorize_ms = 0.0;
	double solve_ms = 0.0;
	int iterations = -1;
	double error = -1.0;
	double rel_error = -1.0;
};

template <typename SolverT>
SolverStats modelTimeStep(double t, allParameters* paramsPtr, SolverT& solver, allVariables* varsPtr, std::vector<Stimulation>& stims, std::unique_ptr<APInjection>& ap_inj);

void calculateNai(allParameters* paramsPtr, allVariables* varsPtr);

void calculateKi(allParameters* paramsPtr, allVariables* varsPtr);

void calculateNap(allParameters* paramsPtr, allVariables* varsPtr);

void calculateKp(allParameters* paramsPtr, allVariables* varsPtr);

void calculateNas(allParameters* paramsPtr, allVariables* varsPtr);

void calculateKs(allParameters* paramsPtr, allVariables* varsPtr);

void calculateMembraneFlux(allParameters* paramsPtr, allVariables* varsPtr);

void calculateEmNa(allParameters* paramsPtr, allVariables* varsPtr);

void calculateEmK(allParameters* paramsPtr, allVariables* varsPtr);

void calculateEiNa(allParameters* paramsPtr, allVariables* varsPtr);

void calculateEiK(allParameters* paramsPtr, allVariables* varsPtr);

void calculateEpNa(allParameters* paramsPtr, allVariables* varsPtr);

void calculateEpK(allParameters* paramsPtr, allVariables* varsPtr);

void calculateEbNa(allParameters* paramsPtr, allVariables* varsPtr);

void calculateEbK(allParameters* paramsPtr, allVariables* varsPtr);

void calculateEsNa(allParameters* paramsPtr, allVariables* varsPtr);

void calculateEsK(allParameters* paramsPtr, allVariables* varsPtr);

void calculateGiNa(allParameters* paramsPtr, allVariables* varsPtr);

void calculateGiK(allParameters* paramsPtr, allVariables* varsPtr);

void calculateGpNa(allParameters* paramsPtr, allVariables* varsPtr);

void calculateGpK(allParameters* paramsPtr, allVariables* varsPtr);

void calculateGsNa(allParameters* paramsPtr, allVariables* varsPtr);

void calculateGsK(allParameters* paramsPtr, allVariables* varsPtr);

void calculateIinj(int pulsetidx, allParameters* paramsPtr, allVariables* varsPtr);

void calculateVe(allParameters* paramsPtr, allVariables* varsPtr);

template <typename SolverT>
SolverStats solveCrankNicolsonMethod(allParameters* paramsPtr, SolverT& solver, allVariables* varsPtr);

void calculateIi(allParameters* paramsPtr, allVariables* varsPtr);

void calculateIp(allParameters* paramsPtr, allVariables* varsPtr);

void calculateIb(allParameters* paramsPtr, allVariables* varsPtr);

void calculateIs(allParameters* paramsPtr, allVariables* varsPtr);

void calculateDerivedValues(allParameters* paramsPtr, allVariables* varsPtr);

void calculateVm(allParameters* paramsPtr, allVariables* varsPtr);

void calculateIm(allParameters* paramsPtr, allVariables* varsPtr);

template <typename SolverT>
SolverStats solveLinearSystem(SolverT& solver, SpMat& mat, Eigen::VectorXd& r, Eigen::VectorXd& output)
{
	SolverStats stats;
	Eigen::ComputationInfo result;

	auto t0 = std::chrono::steady_clock::now();
	solver.factorize(mat);
	result = solver.info();
	auto t1 = std::chrono::steady_clock::now();
	stats.factorize_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

	t0 = std::chrono::steady_clock::now();
	output = solver.solve(r);
	result = solver.info();
	t1 = std::chrono::steady_clock::now();
	stats.solve_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

	if constexpr (requires(SolverT& s) { s.iterations(); s.error(); }) {
		double rel_residual = (mat * output - r).norm() / r.norm();

		stats.iterations = solver.iterations();
		stats.error = solver.error();
		stats.rel_error = rel_residual;
	}
	
	if (result != Eigen::Success) {
		return stats;
	}

	stats.success = output.allFinite();
	return stats;
}
