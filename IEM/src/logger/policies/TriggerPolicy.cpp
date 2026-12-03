//
// Created by kopal on 6/2/2026.
//

#include "TriggerPolicy.h"

#include <spdlog/spdlog.h>

#include "ILoggerPolicy.h"
#include "Introspection.h"

using enum TRIGGER_TYPE;

constexpr std::optional<TRIGGER_TYPE> parse_type(std::string_view s) {

    constexpr std::array table{
        std::pair{"rising",  RISING},
        std::pair{"falling",   FALLING},
        std::pair{"both",  BOTH}
    };

    for (const auto& [name, value] : table) {
        if (s == name) {
            return value;
        }
    }

    return std::nullopt;
}

TriggerPolicy::TriggerPolicy(std::string name, std::vector<int> cids, double level, double duration, TRIGGER_TYPE trigger_type)
    : last_value(cids.size()), name_(name), cids_(cids), level_(level), duration_(duration), trigger_type_(trigger_type)
{
    spdlog::info("[TriggerPolicy] - Monitoring {} ~ {}", this->name_, this->level_);
}

std::expected<TriggerPolicy, std::error_code>
Runtime::MakeTriggerPolicy(const Config::TriggerPolicyConfig& config, const allParameters&, const std::vector<int>& cids)
{
    return TriggerPolicy{config.var, cids, config.threshold, config.duration, config.condition};
}


void TriggerPolicy::push(double time, allVariables &vars)
{
    // double this_value = getVar(vars);
    Eigen::VectorXd values = Introspection::get(this->name_, vars, this->cids_);

    if (vars.tidx == 0)
    {
        this->last_value = values;
        return;
    }

    bool rising = false;
    bool falling = false;
    for (size_t cid = 0; cid < values.size(); cid++)
    {
        rising |= (values[cid] > this->level_) && (this->last_value[cid] <= this->level_);
        falling |= (values[cid] < this->level_) && (this->last_value[cid] >= this->level_);
    }

    bool edge = false;
    edge |= rising && (this->trigger_type_ == RISING);
    edge |= falling && (this->trigger_type_ == FALLING);
    edge |= (rising || falling) && (this->trigger_type_ == BOTH);

    if (edge)
    {
        this->triggered = true;
        this->trigger_time = time;

        spdlog::info("[TriggerPolicy] - Triggered!");
    }
    else if (this->triggered && (time > (this->trigger_time + this->duration_)))
    {
        this->triggered = false;
    }

    this->last_value = values;
}

bool TriggerPolicy::active()
{
    return this->triggered;
}
