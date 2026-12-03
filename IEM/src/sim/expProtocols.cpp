/* Fiber Modeling
File: expProtocols.cpp
Author: Grace Foxworthy
*/

/* Include Statements */
#include <cmath>
#include <vector>
#include <string>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <fmt/format.h>

#include <cereal/archives/json.hpp>
#include <spdlog/spdlog.h>

#include "definitions.h"
#include "expProtocols.h"

#include "Checkpoint.h"
#include "modelEqns.h"

template <typename SolverT>
void runProtocol_TestAP(allParameters* paramsPtr, SolverT& solver, allVariables* varsPtr, std::unordered_map<std::string, std::unique_ptr<H5VarLogger>>& logs, std::vector<Stimulation> &stims, std::unique_ptr<APInjection> &ap_inj, volatile std::sig_atomic_t &sigIntFlag, std::filesystem::path checkpoint_dir) {

	/* Initialize and Start Timer */

	auto t_start = std::chrono::steady_clock::now();
	auto t_now = std::chrono::steady_clock::now();
	double last_print = 0;
	int last_checkpoint = 0;

	uint64_t Tidx = paramsPtr->t.duration / paramsPtr->t.dt;

	// TODO: Fix this! varsPtr->tidx should be a uint64_t, but this changes the
	// contract and would prevent old checkpoints from loading
	uint64_t j0 = static_cast<uint32_t>(varsPtr->tidx);

	for (uint64_t j = j0; j <= Tidx; j++)
	{
		if (sigIntFlag != 0) {
			spdlog::info("Interrupted simulation! Stopping...");
			break;
		}

		varsPtr->tidx = j;

		t_now = std::chrono::steady_clock::now();
		double clock_time = std::chrono::duration<double, std::milli>(t_now - t_start).count();
		if ((clock_time - last_print) > 1000) {
			last_print = clock_time;

			double percent_done = (( double ) j) / Tidx;
			double est_time = clock_time / percent_done;

			std::stringstream msg;
			msg << "( ";
			
			msg << "sim=";
			msg << std::fixed << std::setprecision(1) << j * paramsPtr->t.dt;
			msg << "/";
			msg << paramsPtr->t.duration;
			msg << "ms, ";

			msg << "real=";
			msg << clock_time / (1000 * 60);
			msg << "/";
			msg << est_time / (1000 * 60);
			msg << "min, ";

			msg << std::setprecision(2) << percent_done*100 << "%";

			msg << " ) - ";
			msg << "Simulation is done with " << j << " out of " << Tidx << " steps.";
			spdlog::info(msg.str());
		}

		int sim_sec = floor(j*paramsPtr->t.dt / 1000);
		if (sim_sec != last_checkpoint)
		{
			Checkpoint::save(*varsPtr, checkpoint_dir / fmt::format("{:02}.checkpoint", sim_sec));
			last_checkpoint = sim_sec;
		}

		for (auto& log : logs | std::views::values)
		{
			log->push(j * paramsPtr->t.dt, *paramsPtr, *varsPtr);
		}

		SolverStats stats = modelTimeStep(j*paramsPtr->t.dt, paramsPtr, solver, varsPtr, stims, ap_inj);
		if (!stats.success)
		{
			for (auto& log : logs | std::views::values)
			{
				log->push(j * paramsPtr->t.dt, *paramsPtr, *varsPtr);
			}
			spdlog::default_logger()->flush();
			spdlog::error("Failed to perform model step: {}", j);
			break;
		}
	}

	for (auto& log : logs | std::views::values)
	{
		log->flush(*paramsPtr);
	}

	/* Print Model Run Time */
	auto t_end = std::chrono::steady_clock::now();
	auto sim_time = std::chrono::duration<double, std::milli>(t_end - t_start).count() / 1000;
	spdlog::info("AP Propagation took {} s", sim_time);
	t_start = t_end;

	/* Print Save Time */
	t_end = std::chrono::steady_clock::now();
	auto save_time = std::chrono::duration<double, std::milli>(t_end - t_start).count() / 1000;
	spdlog::info("Saving data took {} s", save_time);
}

template void runProtocol_TestAP<SparseLUSolver>(allParameters* paramsPtr, SparseLUSolver& solver, allVariables* varsPtr, std::unordered_map<std::string, std::unique_ptr<H5VarLogger>>& logs, std::vector<Stimulation> &stims, std::unique_ptr<APInjection> &ap_inj, volatile std::sig_atomic_t &sigIntFlag, std::filesystem::path checkpoint_dir);
template void runProtocol_TestAP<GMRESSolver>(allParameters* paramsPtr, GMRESSolver& solver, allVariables* varsPtr, std::unordered_map<std::string, std::unique_ptr<H5VarLogger>>& logs, std::vector<Stimulation> &stims, std::unique_ptr<APInjection> &ap_inj, volatile std::sig_atomic_t &sigIntFlag, std::filesystem::path checkpoint_dir);
template void runProtocol_TestAP<BiCSolver>(allParameters* paramsPtr, BiCSolver& solver, allVariables* varsPtr, std::unordered_map<std::string, std::unique_ptr<H5VarLogger>>& logs, std::vector<Stimulation> &stims, std::unique_ptr<APInjection> &ap_inj, volatile std::sig_atomic_t &sigIntFlag, std::filesystem::path checkpoint_dir);