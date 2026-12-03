/* Fiber Modeling
File: expProtocols.h
Author: Grace Foxworthy
*/

#pragma once

#include <csignal>

#include "definitions.h"
#include "ILogger.h"

#include "APInjection.h"
#include "H5VarLogger.h"
#include "Stimulation.h"

template <typename SolverT>
void runProtocol_TestAP(allParameters* paramsPtr, SolverT& solver, allVariables* varsPtr, std::unordered_map<std::string, std::unique_ptr<H5VarLogger>>& logs, std::vector<Stimulation> &stims, std::unique_ptr<APInjection> &ap_inj, volatile std::sig_atomic_t &sigIntFlag, std::filesystem::path checkpoint_dir);

