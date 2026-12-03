//
// Created by kopal on 7/21/2026.
//

#include "Config.h"

#include <rfl/json.hpp>

namespace Config
{
    Experiment LoadExperiment(std::filesystem::path input)
    {
        auto result = rfl::json::load<Config::Experiment, rfl::NoExtraFields>(input.string());
        if (!result)
        {
            throw std::runtime_error("Could not parse exp.json: " + result.error().what());
        }
        auto config = result.value();
        return config;
    }

    std::string GenerateExperimentSchema()
    {
        return rfl::json::to_schema<Config::Experiment, rfl::DefaultIfMissing>(rfl::json::pretty);
    }

}
