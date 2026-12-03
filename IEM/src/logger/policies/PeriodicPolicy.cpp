//
// Created by kopal on 6/3/2026.
//

#include "PeriodicPolicy.h"

#include <cstdint>

PeriodicPolicy::PeriodicPolicy(double period_ms, double duration_ms)
    : period_ms_(period_ms), duration_ms_(duration_ms)
{}

void PeriodicPolicy::push(double time, allVariables& vars)
{
    uint64_t this_period_num = static_cast<uint64_t>(std::floor(time/period_ms_));
    bool diff_period = this_period_num != period_num_;

    if (diff_period)
    {
        period_num_ = this_period_num;
        this->active_ = true;
        this->period_end_ = time + this->duration_ms_;
    }
    else if (time >= this->period_end_)
    {
        // Intentionally use an `else` so that `active` is
        // always true for at least one sample
        this->active_ = false;
    }
}

bool PeriodicPolicy::active()
{
    return this->active_;
}

static_assert(std::is_move_constructible_v<PeriodicPolicy>);
static_assert(std::is_nothrow_move_constructible_v<PeriodicPolicy>);

std::expected<PeriodicPolicy, std::error_code>
Runtime::MakePeriodicPolicy(const Config::PeriodicPolicyConfig& config, const allParameters&)
{
    return PeriodicPolicy{config.period, config.duration};
}
