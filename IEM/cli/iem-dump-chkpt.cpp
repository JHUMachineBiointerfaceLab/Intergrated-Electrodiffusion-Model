//
// Created by fridmanlab on 9/30/26.
//

#include <rfl.hpp>
#include <filesystem>
#include <argparse/argparse.hpp>
#include <spdlog/spdlog.h>

#include "Config.h"
#include "Checkpoint.h"
#include "definitions.h"
#include "H5VarLogger.h"

// using namespace H5;
namespace fs = std::filesystem;

class TruePolicy: public ILoggerPolicy {
    void push(double time, allVariables &vars) override {};
    bool active() override { return true; };
};

int main(int argc, char *argv[]) {
    argparse::ArgumentParser program("iem-dump-chkpt");

    program.add_argument("exp")
        .help("Path to a file defining the experiment to run")
        .required();
    program.add_argument("input")
        .help("Path to the checkpoint (.chkpt) file.")
        .required();
    program.add_argument("output")
        .help("Path to use for saving the H5 output.")
        .required();

    try {
        program.parse_args(argc, argv);
    }
    catch (const std::exception& err) {
        spdlog::error(err.what());
        std::exit(-1);
    }

    auto exp_filepath = program.get<std::string>("exp");
    auto in_chkpt_filepath = program.get<std::string>("input");
    auto out_h5_filepath = program.get<std::string>("output");

    fs::path exp_path(exp_filepath);
    fs::path in_path(in_chkpt_filepath);
    fs::path out_path(out_h5_filepath);

    std::ifstream exp_file(exp_filepath);
    if (!exp_file.is_open()) {
        spdlog::error("Could not open {}", exp_filepath);
        return 1;
    }
    exp_file.close();

    Config::Experiment ver_wrapper = Config::LoadExperiment(exp_path);
    Config::ExperimentV1 exp;
    if (auto* v1 = rfl::get_if<Config::ExperimentV1>(&ver_wrapper.variant()))
    {
        spdlog::info("Experiment: {}", v1->config.name);
        exp = *v1;
    }
    allParameters params = defineModelParameters(exp);

    if (!exists(in_path)) {
        spdlog::error("Checkpoint file doesn't exist! {}", in_chkpt_filepath);
        std::exit(-1);
    }
    if (exists(out_path)) {
        spdlog::error("Output H5 file already exists! {}", out_h5_filepath);
        std::exit(-1);
    }

    auto vars = Checkpoint::load<allVariables>(in_path);

    std::size_t hash = std::hash<std::string>{}(in_chkpt_filepath);
    std::stringstream ss;
    ss << std::hex << std::setw(sizeof(size_t) * 2) << std::setfill('0') << hash;
    auto temp_dir_name = "fiber_" + ss.str();
    auto temp_dir = fs::temp_directory_path() / temp_dir_name;
    fs::create_directory(temp_dir);

    auto tp = TruePolicy();

    Config::LoggerConfig logger_config {
        .buffer_duration = 1,
        .period =  1,
        .vars = rfl::Literal<"all">(),
        .compartments = rfl::Literal<"all">(),
        .policies = {}
    };
    auto logger_ret = Runtime::MakeLogger(logger_config, params, temp_dir);
    if (!logger_ret.has_value()) {
        spdlog::error("Unable to create the logger");
        std::exit(-1);
    }
    auto& logger = logger_ret.value();
    logger->registerPolicy(&tp);

    uint64_t tidx = static_cast<uint32_t>(vars.tidx);
    logger->push(tidx * params.t.dt, params, vars);
    logger->close();

    auto src = temp_dir / fmt::format("{:02d}.h5", static_cast<uint32_t>(round((tidx * params.t.dt) / 1000)));
    std::error_code ec;
    fs::copy(src, out_path, fs::copy_options::none, ec);

    if (ec) {
        spdlog::error(ec.message());
        std::exit(-1);
    }

    fs::remove_all(temp_dir);
    spdlog::info("Done");

    std::exit(0);
}