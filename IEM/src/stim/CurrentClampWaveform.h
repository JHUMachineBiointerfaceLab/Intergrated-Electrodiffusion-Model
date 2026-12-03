//
// Created by kopal on 6/23/2026.
//

#ifndef FIBERMODELING_CURRENTCLAMPWAVEFORM_H
#define FIBERMODELING_CURRENTCLAMPWAVEFORM_H

#include "IStimWaveform.h"
#include "PeriodicWaveform.h"
#include "ConfigUtils.h"

#include <rfl.hpp>

namespace Config
{
    struct CurrentClampWaveformConfig
    {
        double amplitude;
        double target_vm;
        InjectionPosition x;
        double frequency;
        rfl::DefaultVal<double> delay = 0;
    };
}

class CurrentClampWaveform : public IStimWaveform
{
    enum class CCWState
    {
        STIMULATING,
        IDLE,
    };

    double amp_;
    double target_vm_;
    double period_;
    int idx_;
    double delay_;

    double last_period_idx = 0;
    CCWState state = CCWState::STIMULATING;

public:
    CurrentClampWaveform(double amp, double target_vm, int idx, double frequency, double delay)
    : amp_(amp), target_vm_(target_vm), period_(1000.0/frequency), idx_(idx), delay_(delay) {};

    double current(double t, allVariables& state) override
    {
        double this_period_idx = floor(t / period_);
        double period_t = fmod(t, this->period_);

        if (this->state == CCWState::STIMULATING)
        {
            if (period_t < this->delay_)
            {
                return 0;
            }
            if (state.V[0][this->idx_] < this->target_vm_)
            {
                return amp_;
            }
            else
            {
                this->state = CCWState::IDLE;
            }
        }
        else if (this->state == CCWState::IDLE)
        {
            if (this->last_period_idx != this_period_idx)
            {
                this->state = CCWState::STIMULATING;
                this->last_period_idx = this_period_idx;
            }
        }
        return 0;
    }
};

namespace Runtime
{
    [[nodiscard]]
    std::expected<CurrentClampWaveform, std::error_code>
    inline MakeCurrentClampWaveform(const Config::CurrentClampWaveformConfig& config, const allParameters& p)
    {
        auto xid = Config::ResolveCID(Config::ResolvePosition(config.x, p), p);

        return CurrentClampWaveform(
            config.amplitude,
            config.target_vm,
            xid,
            config.frequency,
            config.delay.get()
        );
    }
}

#endif //FIBERMODELING_CURRENTCLAMPWAVEFORM_H
