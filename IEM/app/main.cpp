/* Fiber Modeling
File: main.cpp
Author: Grace Foxworthy
*/

/* Include Statements */
#include <cmath>
#include <numeric>
#include <functional>
#include <vector>
#include <string>
#include <time.h>
#include <iomanip>
#include <iostream>
#include <filesystem>
#include <fstream>
#include <csignal>

#include <H5Cpp.h>

#define CEREAL_THREAD_SAFE 1

#include <regex>
#include <eigen3/unsupported/Eigen/IterativeSolvers>
#include <cereal/archives/json.hpp>
#include <cereal/types/vector.hpp>
#include <argparse/argparse.hpp>
#include <spdlog/spdlog.h>
#include <spdlog/sinks/stdout_color_sinks.h>
#include <spdlog/sinks/basic_file_sink.h>
#include <fmt/format.h>
#include <rfl/json/load.hpp>

#include "Checkpoint.h"
#include "APInjection.h"
#include "definitions.h"
#include "expProtocols.h"
#include "dataManagement.h"

#include "H5VarLogger.h"
#include "Stimulation.h"

#include "GitInfo.h"
#include "BuildInfo.h"
#include "Config.h"

using namespace H5;
namespace fs = std::filesystem;

volatile std::sig_atomic_t sigIntFlag = 0;
void signal_handler(int signal) {
	if (signal == SIGINT) {
		sigIntFlag = SIGINT;
	}
}


void initModel(allParameters& params, allVariables& vars, const Config::ExperimentV1& exp)
{
	std::string model_type = rfl::visit(Config::overloaded{
		[](const auto& f) { return f.base.get().model; }
	}, exp.fiber.variant());

	if (model_type == "McIntyre")
	{
		params.channels.Q10.Nav1x6m = 2.2;
		params.channels.Q10.Nav1x6h = 2.9;
		params.channels.Q10.Nap = 2.2;
		params.channels.Q10.Kslow = 3.0;		// WRT 36 C !!!
		params.channels.Q10.Kfast = 1;

		vars.ionChannels.mc.fastNa.enabled =		{ false, false, false, true };
		vars.ionChannels.mc.persistentNa.enabled =	{ false, false, false, true };
		vars.ionChannels.mc.slowK.enabled =			{ false, false, false, true };
		vars.ionChannels.mc.fastK.enabled =			{ false, true,  false, false };
		vars.ionChannels.leak.leak.enabled =		{ true,  true,  false, true };

		vars.ionChannels.mc.fastNa.gbar = 3000.0;
		vars.ionChannels.mc.persistentNa.gbar = 50.0;
		vars.ionChannels.mc.slowK.gbar = 70.0;
		vars.ionChannels.mc.fastK.gbar = 20.0;

		// Near values that conserve charge
		vars.ionChannels.leak.leak.gL_K.setConstant(4, 0.1);
		vars.ionChannels.leak.leak.gL_Na.setConstant(4, 0.06);
		vars.ionChannels.leak.leak.gL_K[NR] = 4.3924;
		vars.ionChannels.leak.leak.gL_Na[NR] = 0;
	}
	else if (model_type == "Bellinger")
	{
		params.channels.Q10.Nav1x6m = 2.2;
		params.channels.Q10.Nav1x6h = 2.9;
		params.channels.Q10.Nap = 2.2;
		params.channels.Q10.Kslow = 3.0;		// WRT 36 C !!!
		params.channels.Q10.Kfast = 1;
		params.channels.Q10.pump = 3;

		vars.ionChannels.bell.fastNa.enabled =		{ false, false, false, true };
		vars.ionChannels.bell.persistentNa.enabled ={ false, false, false, true };
		vars.ionChannels.bell.slowK.enabled =		{ false, false, false, true };
		vars.ionChannels.bell.fastK.enabled =		{ false, true,  false, false };
		vars.ionChannels.bell.pump.enabled =		{ true,  true,  true,  true };
		vars.ionChannels.leak.leak.enabled =		{ true,  true,  true, true };

		vars.ionChannels.bell.fastNa.gbar = 3000.0;
		vars.ionChannels.bell.persistentNa.gbar = 50.0;
		vars.ionChannels.bell.slowK.gbar = 70.0;
		vars.ionChannels.bell.fastK.gbar = 20.0;
		vars.ionChannels.bell.pump.gbar = 2.46; // uA/cm2

		vars.ionChannels.bell.fastK.gbar /= 50;

		// Near values that conserve charge
		vars.ionChannels.leak.leak.gL_K.setConstant(4, 0.005186);
		vars.ionChannels.leak.leak.gL_Na.setConstant(4, 0.00216);

		// TODO: gL[NR] should equal 5 to match the original model
		// vars.ionChannels.leak.leak.gL_K[NR] = 4.3924;
		// vars.ionChannels.leak.leak.gL_Na[NR] = 0;
		vars.ionChannels.leak.leak.gL_K[NR] = 4.8428;
		vars.ionChannels.leak.leak.gL_Na[NR] = 0.0987;
	}
	else if (model_type == "MRG")
	{
		params.channels.Q10.Nav1x6m = 2.2;
		params.channels.Q10.Nav1x6h = 2.9;
		params.channels.Q10.Nap = 2.2;
		params.channels.Q10.Kslow = 3.0;		// WRT 36 C !!!
		params.channels.Q10.Kfast = 1;

		vars.ionChannels.mrg.fastNa.enabled =		{ false, false, false, true };
		vars.ionChannels.mrg.persistentNa.enabled =	{ false, false, false, true };
		vars.ionChannels.mrg.slowK.enabled =		{ false, false, false, true };
		vars.ionChannels.mrg.fastK.enabled =		{ false, false, false, false };
		vars.ionChannels.leak.leak.enabled =		{ true,  true,  false, true };

		vars.ionChannels.mrg.fastNa.gbar = 3000.0;
		vars.ionChannels.mrg.persistentNa.gbar = 10.0;
		vars.ionChannels.mrg.slowK.gbar = 80.0;
		vars.ionChannels.mrg.fastK.gbar = 0.0;

		vars.ionChannels.leak.leak.gL_K.setConstant(4, 0.1);
		vars.ionChannels.leak.leak.gL_Na.setConstant(4, 0.0135);
		vars.ionChannels.leak.leak.gL_K[NR] = 7;
		vars.ionChannels.leak.leak.gL_Na[NR] = 0.00;
	}
	else if (model_type == "Mirz")
	{
		params.channels.Q10.Nav1x6m = 2.2;
		params.channels.Q10.Nav1x6h = 2.9;
		params.channels.Q10.Nap = 2.2;
		params.channels.Q10.Kslow = 3;
		params.channels.Q10.Kfast = 1;

		vars.ionChannels.mirz.fastNa.enabled =		{ false, false, false, true };
		vars.ionChannels.mirz.persistentNa.enabled ={ false, false, false, true };
		vars.ionChannels.mirz.slowK.enabled =		{ false, false, false, true };
		vars.ionChannels.mirz.pump.enabled =		{ true,  true,  false, true };
		vars.ionChannels.leak.leak.enabled =		{ true,  true,  false, true };

		vars.ionChannels.mirz.fastNa.gbar = 3000.0;
		vars.ionChannels.mirz.persistentNa.gbar = 10.0;
		vars.ionChannels.mirz.slowK.gbar = 80.0;
		vars.ionChannels.mirz.pump.gbar = 1.8;

		vars.ionChannels.leak.leak.gL_K.setConstant(4, 5.0);
		vars.ionChannels.leak.leak.gL_Na.setConstant(4, 0.0);
	}
	else if (model_type == "Tigerholm")
	{
		params.channels.Q10.Nav1x7 = 2.5;
		params.channels.Q10.Nav1x8 = 2.5;
		params.channels.Q10.Nav1x9 = 2.5;
		params.channels.Q10.Kdr = 3.3;
		params.channels.Q10.KM = 3.3;
		params.channels.Q10.KA = 3.3;
		params.channels.Q10.KNa = 3.3;
		params.channels.Q10.HCN = 3.0;

		vars.ionChannels.tiger.nav1x7.enabled[CC] = true;
		vars.ionChannels.tiger.nav1x8.enabled[CC] = true;
		vars.ionChannels.tiger.nav1x9.enabled[CC] = true;
		vars.ionChannels.tiger.kdr.enabled[CC] = true;
		vars.ionChannels.tiger.km.enabled[CC] = true;
		vars.ionChannels.tiger.ka.enabled[CC] = true;
		vars.ionChannels.tiger.kna.enabled[CC] = true;
		vars.ionChannels.tiger.hcn.enabled[CC] = true;
		vars.ionChannels.tiger.pump.enabled[CC] = true;
		vars.ionChannels.leak.leak.enabled[CC] = true;

		vars.ionChannels.tiger.nav1x7.gbar = 106.6439;
		vars.ionChannels.tiger.nav1x8.gbar = 242.7124;
		vars.ionChannels.tiger.nav1x9.gbar = 0.0948;
		vars.ionChannels.tiger.kdr.gbar = 18.0017;
		vars.ionChannels.tiger.km.gbar = 6.9733;
		vars.ionChannels.tiger.ka.gbar = 12.7555;
		vars.ionChannels.tiger.kna.gbar = 0.42;
		vars.ionChannels.tiger.hcn.gbar = 2.5377;
		vars.ionChannels.tiger.pump.gbar = 4.8;

		vars.ionChannels.leak.leak.gL_Na.setConstant(4, 0.0);
		vars.ionChannels.leak.leak.gL_K.setConstant(4, 0.0);
	}
	else
	{
		throw std::runtime_error("Unknown model type!");
	}

	params.channels.Q10.Nav1x6m = pow(params.channels.Q10.Nav1x6m, (params.constants.TC - 20.0) / 10.0);
	params.channels.Q10.Nav1x6h = pow(params.channels.Q10.Nav1x6h, (params.constants.TC - 20.0) / 10.0);
	params.channels.Q10.Nav1x7 = pow(params.channels.Q10.Nav1x7, (params.constants.TC - 21.0) / 10.0);
	params.channels.Q10.Nav1x8 = pow(params.channels.Q10.Nav1x8, (params.constants.TC - 22.0) / 10.0);
	params.channels.Q10.Nav1x9 = pow(params.channels.Q10.Nav1x9, (params.constants.TC - 21.0) / 10.0);
	params.channels.Q10.Nap = pow(params.channels.Q10.Nap, (params.constants.TC - 22.0) / 10.0);
	params.channels.Q10.Kdr = pow(params.channels.Q10.Kdr, (params.constants.TC - 22.0) / 10.0);
	params.channels.Q10.Kfast = pow(params.channels.Q10.Kfast, (params.constants.TC - 22.0) / 10.0);
	params.channels.Q10.KM = pow(params.channels.Q10.KM, (params.constants.TC - 21.0) / 10.0);
	params.channels.Q10.KA = pow(params.channels.Q10.KA, (params.constants.TC - 23.0) / 10.0);
	params.channels.Q10.KNa = pow(params.channels.Q10.KNa, (params.constants.TC - 22.0) / 10.0);
	params.channels.Q10.HCN = pow(params.channels.Q10.HCN, (params.constants.TC - 22.0) / 10.0);
	params.channels.Q10.Kslow = pow(params.channels.Q10.Kslow, (params.constants.TC - 36.0) / 10.0);
	params.channels.Q10.pump = pow(params.channels.Q10.pump, (params.constants.TC - 37.0) / 10.0);

	leak_init(&params, &vars.ionChannels);
	MIRZ::INIT(&params, &vars.ionChannels);
	MCINTYRE::INIT(&params, &vars.ionChannels);
	MRG02::INIT(&params, &vars.ionChannels);
	TIGER::INIT(&params, &vars.ionChannels);
	BELLINGER::INIT(&params, &vars.ionChannels);

	if (model_type == "Tigerholm")
	{
		auto [ gLNa, gLK, extra_iNa, extra_iK ] = calculate_leak_g(&params, &vars.ionChannels);
		spdlog::info("gLNa: {}, gLK {}, extra_iNa: {}, extra_iK: {}", gLNa, gLK, extra_iNa, extra_iK);
		vars.ionChannels.leak.leak.gL_Na.setConstant(4, gLNa);
		vars.ionChannels.leak.leak.gL_K.setConstant(4, gLK);
		vars.ionChannels.tiger.pump.extra_iNa = extra_iNa;
		vars.ionChannels.tiger.pump.extra_iK = extra_iK;
		leak_init(&params, &vars.ionChannels);
		TIGER::NaKpump_init(&params, &vars.ionChannels);
	}
}

void init_text_logger(fs::path log_file_path, std::string exp_name, bool resume) {
	auto console_sink = std::make_shared<spdlog::sinks::stdout_color_sink_mt>();
	auto file_sink = std::make_shared<spdlog::sinks::basic_file_sink_mt>(log_file_path.string(), !resume);

	console_sink->set_level(spdlog::level::info);
	file_sink->set_level(spdlog::level::trace);

	auto logger = std::make_shared<spdlog::logger>(
		"default",
		spdlog::sinks_init_list{console_sink, file_sink}
	);
    logger->set_pattern("[%Y-%m-%d %H:%M:%S] [%^%l%$] [" + exp_name + "] %v");
	spdlog::set_default_logger(logger);
}

void display_version()
{
	spdlog::info("Build Timestamp: {}", BuildInfo::timestamp_utc);
	spdlog::info("Compiler: {} {}", BuildInfo::compiler_id, BuildInfo::compiler_version);
	spdlog::info("Target: {} {}", BuildInfo::target_os, BuildInfo::target_arch);
	spdlog::info("Configuration: {}", BuildInfo::configuration);
	spdlog::info("CI Build: {}", BuildInfo::ci_build_id);

	spdlog::info("Commit: {}", GitInfo::git_commit_sha);
	spdlog::info("Dirty: {}", GitInfo::git_state);
}

/* Main Function */
int main(int argc, char *argv[]) {

	std::signal(SIGINT, signal_handler);

	argparse::ArgumentParser program("IEM");
	
	program.add_argument("exp")
		.help("Path to a file defining the experiment to run")
		.required();

	program.add_argument("--resume")
		.help("Resume a simulation from the last checkpoint")
		.flag();

	program.add_argument("--ablate")
		.metavar("<path>")
		.help("JSON file specifying parameters to hold at constant values");

	program.add_argument("--version")
		.flag();

	program.add_argument("--generate-exp-schema")
		.help("Generate the JSON schema that describes the exp.json files")
		.flag();

	program.add_argument("--validate-exp")
		.help("Make sure the specified exp.json can be loaded successfully")
		.flag();

	try {
		program.parse_args(argc, argv);
	} 
	catch (const std::exception& err) {
		spdlog::error(err.what());
		std::exit(-1);
	}

	auto exp_filepath = program.get<std::string>("exp");
	bool resume = program["--resume"] == true;
	bool version = program["--version"] == true;
	bool generate_schema = program["--generate-exp-schema"] == true;
	bool validate_schema = program["--validate-exp"] == true;

	if (version)
	{
		display_version();
		exit(0);
	}

	if (generate_schema)
	{
		std::cout << Config::GenerateExperimentSchema() << std::endl;
		exit(0);
	}

	if (validate_schema && resume)
	{
		spdlog::error("Invalid options. Cannot validate and resume at the same time.");
		exit(-1);
	}

	std::map<std::string, float> ablation;
	if (auto ablate_arg = program.present<std::string>("--ablate"))
	{
		fs::path ablate_path(*ablate_arg);
		if (!exists(ablate_path))
		{
			spdlog::error("Invalid path passed to --ablate");
			exit(-1);
		}

		auto result = rfl::json::load<std::map<std::string, float>>(ablate_path.string());
		if (!result)
		{
			spdlog::error("Could not load {}", ablate_path.string());
			exit(-1);
		}

		ablation = result.value();
	}

	spdlog::info("Fiber Modeling");

	fs::path exp_path(exp_filepath);
	fs::path exp_root = exp_path.parent_path();
	spdlog::info("Opening {}", exp_filepath);

	std::ifstream exp_file(exp_filepath);
	if (!exp_file.is_open()) {
		spdlog::error("Could not open {}", exp_filepath);
		return 1;
	}

	Config::Experiment ver_wrapper = Config::LoadExperiment(exp_path);
	Config::ExperimentV1 exp;
	if (auto* v1 = rfl::get_if<Config::ExperimentV1>(&ver_wrapper.variant()))
	{
		spdlog::info("Experiment: {}", v1->config.name);
		exp = *v1;
	}

	init_text_logger(exp_root / "log.txt", exp.config.name, resume);
	display_version();

	fs::path output_dir = exp_root / exp.config.output;
	spdlog::info("Output Directory: {}", output_dir.string());
	fs::path checkpoint_dir = output_dir  / "checkpoints";
	// If we're not resuming a previous run, remove all the previous data
	if (!resume && !validate_schema && exists(output_dir))
	{
		fs::remove_all(output_dir);
	}
	fs::create_directories(output_dir);
	fs::create_directories(checkpoint_dir);

	allParameters threadParams = defineModelParameters(exp);
	threadParams.ablate = ablation;
	allVariables threadVars = initializeNewVariables(threadParams, exp);
	initModel(threadParams, threadVars, exp);
	if (resume)
	{
		// TODO: Synchronize checkpoints and log file iterations
		// We currently don't enforce (beyond this branch) that the log files are
		// synchronized with the checkpoints. This presents the dangerous edge case
		// of resuming a simulation and appending data to an existing log file and
		// inserting multiple values for the same timestep.
		// Consider resuming a simulation, stopping it before a checkpoint/log file
		// is saved, and resuming again. This would append redundant data to the log file
		// As a work around, we'll assume that they are synchronized and remove the log file
		// corresponding to the checkpoint that we load

		const std::regex pattern{R"(^(\d+)\.checkpoint$)"};
		std::optional<int> latest;

		std::error_code err;
		std::filesystem::directory_iterator it(checkpoint_dir, err);
		for (auto& entry : it)
		{
			if (!entry.is_regular_file()) continue;
			auto name = entry.path().filename().string();

			std::smatch match;
			if (!std::regex_match(name, match, pattern)) continue;

			int sim_sec = std::stoi(match[1].str());
			if (!latest || sim_sec > latest)
			{
				latest = sim_sec;
			}
		}
		if (!latest) throw std::runtime_error("Could not find any checkpoints to load!");
		threadVars = Checkpoint::load<allVariables>(checkpoint_dir / fmt::format("{:02}.checkpoint", latest.value()));

		std::filesystem::directory_iterator log_it(output_dir, err);
		for( auto& entry : log_it)
		{
			if (!entry.is_directory()) continue;

			auto log_file_path = entry.path() / fmt::format("{:02}.h5", latest.value());
			if (std::filesystem::exists(log_file_path))
			{
				std::filesystem::remove(log_file_path);
			}
		}
	}

	if (threadParams.ablate.contains("EmK"))
		for (auto& vec: threadVars.EmK)	vec.setConstant(threadParams.fiber.C, threadParams.ablate["EmK"]);
	if (threadParams.ablate.contains("EmNa"))
		for (auto& vec : threadVars.EmNa) vec.setConstant(threadParams.fiber.C, threadParams.ablate["EmNa"]);

	if (threadParams.ablate.contains("EiK"))
		for (auto& vec : threadVars.EiK) vec.setConstant(threadParams.fiber.C, threadParams.ablate["EiK"]);
	if (threadParams.ablate.contains("EiNa"))
		for (auto& vec : threadVars.EiNa) vec.setConstant(threadParams.fiber.C, threadParams.ablate["EiNa"]);
	if (threadParams.ablate.contains("EpK"))
		for (auto& vec : threadVars.EpK) vec.setConstant(threadParams.fiber.C, threadParams.ablate["EpK"]);
	if (threadParams.ablate.contains("EpNa"))
		for (auto& vec : threadVars.EpNa) vec.setConstant(threadParams.fiber.C, threadParams.ablate["EpNa"]);

	if (threadParams.ablate.contains("GiK"))
		for (auto& vec : threadVars.GiK) vec.setConstant(threadParams.fiber.C, threadParams.ablate["GiK"]);
	if (threadParams.ablate.contains("GiNa"))
		for (auto& vec : threadVars.GiNa) vec.setConstant(threadParams.fiber.C, threadParams.ablate["GiNa"]);
	if (threadParams.ablate.contains("GpK"))
		for (auto& vec : threadVars.GpK) vec.setConstant(threadParams.fiber.C, threadParams.ablate["GpK"]);
	if (threadParams.ablate.contains("GpNa"))
		for (auto& vec : threadVars.GpNa) vec.setConstant(threadParams.fiber.C, threadParams.ablate["GpNa"]);

	// Vector owns loggers
	std::unordered_map<std::string, std::unique_ptr<H5VarLogger>> loggers;
	std::vector<Stimulation> stims;
	std::unique_ptr<APInjection> injection = nullptr;

	for (const auto& [name, config] : exp.loggers)
	{
		fs::path output_log_path = output_dir / name;
		fs::create_directories(output_log_path);
		auto l = Runtime::MakeLogger(config, threadParams, output_log_path);
		if (l.has_value())
		{
			loggers.insert({ name, std::move(l.value()) });
		}
	}

	for (const auto& stim_config : exp.stim)
	{
		auto exp_stim = Runtime::MakeStimulation(stim_config, threadParams);
		if (exp_stim.has_value())
		{
			stims.push_back(std::move(exp_stim.value()));
			if (stim_config.log != std::nullopt)
			{
				for (const auto& lname : stim_config.log.value())
				{
					loggers.at(lname)->registerPolicy(&stims.back());
				}
			}
		}
	}

	if (exp.ap_injection != std::nullopt)
	{
		auto exp_ap = Runtime::MakeAPInjection(exp.ap_injection.value(), threadParams);
		if (exp_ap.has_value())
		{
			injection = std::move(exp_ap.value());
			if (exp.ap_injection.value().log != std::nullopt)
			{
				for (const auto& lname : exp.ap_injection.value().log.value())
				{
					loggers.at(lname)->registerPolicy(injection.get());
				}
			}
		}
	}
	if (validate_schema)
	{
		spdlog::info("Experiment is valid! {}", exp_path.string());
		exit(0);
	}
	
	SparseLUSolver threadSolver;
	//GMRESSolver threadSolver;
	// BiCSolver threadSolver;

	std::string json_str = cerealizeAxonPatternToJSON(threadParams.fiber);
	fs::path json_path = output_dir / "axonpat.json";
	std::ofstream outputFile(json_path, std::ios::out | std::ios::trunc);

	if (outputFile.is_open()) {
		outputFile << json_str;
		outputFile.close();
		spdlog::info("JSON data successfully written to axonpat.json");
	}
	else {
		spdlog::error("Error: Unable to open file for writing.");
	}

	std::clock_t start = clock();
	runProtocol_TestAP(&threadParams, threadSolver, &threadVars, loggers, stims, injection, sigIntFlag, checkpoint_dir);
	for (auto& log : loggers | std::views::values)
	{
		log->close();
	}

	std::clock_t end = clock();
	double cpu_time_used = ((double)(end - start)) / CLOCKS_PER_SEC;
	spdlog::info("Simulation took {} s ", cpu_time_used);

	return 0;
}