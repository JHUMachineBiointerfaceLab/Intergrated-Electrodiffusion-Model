//
// Created by kopal on 6/3/2026.
//

#ifndef FIBERMODELING_PERIODICPOLICY_H
#define FIBERMODELING_PERIODICPOLICY_H

#include <expected>

#include "ILoggerPolicy.h"

#include <rfl.hpp>

namespace Config
{
    struct PeriodicPolicyConfig
    {
        using Tag = rfl::Literal<"periodic">;

        double period;
        double duration;
    };
}


class PeriodicPolicy : public ILoggerPolicy
{
    bool active_ = false;

    double period_ms_;
    double duration_ms_;

    std::optional<long> period_num_;
    double period_end_ = 0;

public:
    PeriodicPolicy(double period_ms, double duration_ms);

    void push(double time, allVariables& vars) override;
    bool active() override;

};

namespace Runtime
{
    [[nodiscard]]
    std::expected<PeriodicPolicy, std::error_code> MakePeriodicPolicy(const Config::PeriodicPolicyConfig& config, const allParameters& p);
}

#endif //FIBERMODELING_PERIODICPOLICY_H
