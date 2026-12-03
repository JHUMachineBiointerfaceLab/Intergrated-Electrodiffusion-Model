//
// Created by kopal on 7/21/2026.
//

#ifndef FIBERMODELING_ELECTRODES_H
#define FIBERMODELING_ELECTRODES_H

#include <rfl.hpp>

#include "PointElectrode.h"
#include "CuffElectrode.h"

namespace Config
{
    using ElectrodeConfig = rfl::TaggedUnion<"type", PointElectrodeConfig, CuffElectrodeConfig>;
}

namespace Runtime
{
    [[nodiscard]]
    std::expected<std::unique_ptr<IStimElectrode>, std::error_code>
    inline MakeElectrode(const Config::ElectrodeConfig& config, const allParameters& p)
    {
        std::unique_ptr<IStimElectrode> electrode = nullptr;
        const auto electrode_visitor = Config::overloaded
        {
            [&electrode, p](const Config::PointElectrodeConfig& config)
            {
                auto exp_elec = MakePointElectrode(config, p);
                if (exp_elec.has_value()) electrode = std::make_unique<PointElectrode>(exp_elec.value());
            },
            [&electrode, p](const Config::CuffElectrodeConfig& config)
            {
                auto exp_elec = MakeCuffElectrode(config, p);
                if (exp_elec.has_value()) electrode = std::make_unique<CuffElectrode>(exp_elec.value());
            }
        };
        rfl::visit(electrode_visitor, config);
        return electrode;
    }
}

#endif //FIBERMODELING_ELECTRODES_H
