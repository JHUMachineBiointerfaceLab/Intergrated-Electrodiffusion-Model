//
// Created by kopal on 7/21/2026.
//

#ifndef FIBERMODELING_CONFIG_H
#define FIBERMODELING_CONFIG_H

#include <filesystem>
#include <optional>
#include <rfl.hpp>

#include "APInjection.h"
#include "Stimulation.h"
#include "H5VarLogger.h"

namespace Config
{

    struct ExperimentConfig
    {
        std::string name;
        std::filesystem::path output;
    };

    struct ExperimentOptions
    {
        rfl::DefaultVal<bool> inclConductanceChanges = true;
        rfl::DefaultVal<bool> inclMembraneNernstPotentialChanges = true;
        rfl::DefaultVal<bool> inclLongitudinalNernstPotentialsChanges = true;
        rfl::DefaultVal<bool> enableVariableConductance = true;
        rfl::DefaultVal<bool> enableKV = true;
        rfl::DefaultVal<bool> enableNaV = true;
        rfl::DefaultVal<bool> enableKL = true;
        rfl::DefaultVal<bool> enableNaL = true;
        rfl::DefaultVal<bool> enablePumpK = true;
        rfl::DefaultVal<bool> enablePumpNa = true;
        rfl::DefaultVal<bool> enableGipeK = true;
        rfl::DefaultVal<bool> enableGipeNa = true;

        rfl::DefaultVal<bool> enableDiffShell = false;
    };

    struct TimeConfig
    {
        double dt;
        double duration;
    };

    struct BaseFiberConfig
    {
        std::string model;
        double length;
        double Cm;
        double Cb;
        double Gb;
        double rhol;
    };

    struct AFiberPattern
    {
        double diameter_um;
        std::array<double, 4> n;

        std::optional<double> diameter_shell;
    };

    struct AFiberConfig
    {
        using Tag = rfl::Literal<"A">;
        rfl::Flatten<BaseFiberConfig> base;
        AFiberPattern pattern;
    };

    struct CFiberPattern
    {
        double diameter_um;
        double comp_width_um;

        std::optional<double> diameter_shell;
    };

    struct CFiberConfig
    {
        using Tag = rfl::Literal<"C">;
        rfl::Flatten<BaseFiberConfig> base;
        CFiberPattern pattern;
    };

    using FiberConfig = rfl::TaggedUnion<"type", AFiberConfig, CFiberConfig>;

    struct ExperimentV1
    {
        using Tag = rfl::Literal<"1">;
        rfl::Rename<"$schema", std::optional<std::string>> schema;

        ExperimentConfig config;
        std::optional<ExperimentOptions> options;
        TimeConfig t;

        FiberConfig fiber;

        double TC;
        double Vrest;

        double Nae;
        double Nai;
        double Ke;
        double Ki;

        rfl::DefaultVal<double> conductance_factor = 1;

        std::optional<APInjectionConfig> ap_injection;
        std::vector<StimulationConfig> stim;
        std::unordered_map<std::string, LoggerConfig> loggers;
    };

    using Experiment = rfl::TaggedUnion<"version", ExperimentV1>;

    std::string GenerateExperimentSchema();
    Experiment LoadExperiment(std::filesystem::path input);
}

#endif //FIBERMODELING_CONFIG_H
