//
// Created by kopal on 6/2/2026.
//

#ifndef FIBERMODELING_TRIGGERPOLICY_H
#define FIBERMODELING_TRIGGERPOLICY_H

#include <expected>

#include "ILoggerPolicy.h"

#include <rfl.hpp>

enum class TRIGGER_TYPE
{
    RISING,
    FALLING,
    BOTH,
    COUNT,
};

namespace Config
{
    struct TriggerPolicyConfig
    {
        using Tag = rfl::Literal<"trigger">;

        std::string var;
        double threshold;
        double duration;

        TRIGGER_TYPE condition;
    };
}

class TriggerPolicy : public ILoggerPolicy
{
    // Trigger State
    bool triggered = false;
    double trigger_time = 0;
    Eigen::VectorXd last_value;

    // Configuration
    std::string name_;          /// Name of the variable, may not match the `allVariables` name
    std::vector<int> cids_;                /// The index of the compartment to monitor
    double level_;                  /// The tigger level. An edge is detected if the var cross this value
    double duration_;               /// How long the trigger should remain active
    TRIGGER_TYPE trigger_type_;     /// Rising, falling, or both


public:
    TriggerPolicy(std::string name, std::vector<int> cids, double level, double duration, TRIGGER_TYPE trigger_type);

    void push(double time, allVariables &vars) override;
    bool active() override;

};

namespace Runtime
{
    [[nodiscard]]
    std::expected<TriggerPolicy, std::error_code>
    MakeTriggerPolicy(const Config::TriggerPolicyConfig &config, const allParameters &p, const std::vector<int>& cids);
}

#endif //FIBERMODELING_TRIGGERPOLICY_H
