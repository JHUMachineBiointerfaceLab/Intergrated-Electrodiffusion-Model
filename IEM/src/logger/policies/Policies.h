//
// Created by kopal on 7/21/2026.
//

#ifndef FIBERMODELING_POLICIES_H
#define FIBERMODELING_POLICIES_H

#include <expected>

#include "PeriodicPolicy.h"
#include "TriggerPolicy.h"

#include <rfl.hpp>

#include "ConfigUtils.h"

namespace Config
{
    using PolicyConfig = rfl::TaggedUnion<"type", PeriodicPolicyConfig, TriggerPolicyConfig>;
}

namespace Runtime
{
    [[nodiscard]]
    inline std::expected<std::unique_ptr<ILoggerPolicy>, std::error_code>
    MakePolicy(const Config::PolicyConfig& config, const allParameters& p, std::optional<std::vector<int>> cids)
    {
        std::unique_ptr<ILoggerPolicy> policy_ptr = nullptr;
        const auto policy_visitor = Config::overloaded
        {
            [&policy_ptr, p, cids](const Config::TriggerPolicyConfig& tConfig)
            {
                auto policy = MakeTriggerPolicy(tConfig, p, cids.value());
                if (policy.has_value())
                    policy_ptr = std::make_unique<TriggerPolicy>(policy.value());
            },
            [&policy_ptr, p](const Config::PeriodicPolicyConfig& pConfig)
            {
                auto policy = MakePeriodicPolicy(pConfig, p);
                if (policy.has_value())
                    policy_ptr = std::make_unique<PeriodicPolicy>(policy.value());
            }
        };
        rfl::visit(policy_visitor, config.variant());

        return policy_ptr;
    }
}

#endif //FIBERMODELING_POLICIES_H
