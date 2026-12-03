//
// Created by kopal on 7/14/2026.
//

#ifndef FIBERMODELING_ULFWAVEFORM_H
#define FIBERMODELING_ULFWAVEFORM_H

#include "PeriodicWaveform.h"

#include <rfl.hpp>

namespace Config
{
    struct ULFWaveformConfig
    {
        using Tag = rfl::Literal<"ULF">;

        double period;
        double amp;
        std::optional<double> start;
        std::optional<double> end;
    };
}

class ULFWaveform : public PeriodicWaveform
{
private:
    double amp_;
    std::optional<double> start_, end_;

public:
    ULFWaveform(double period, double amp, std::optional<double> start, std::optional<double> end)
    : PeriodicWaveform(period), amp_(amp), start_(start), end_(end) {}

public:
    double current(double t, allVariables &state) override
    {
        if (start_ && t < *start_) return 0.0;
        if (end_   && t > *end_)   return 0.0;

        return PeriodicWaveform::current(t, state);
    }

protected:
    double value(double t) override
    {
        const double tstate = this->period_ / 6;
        const int state = floor(t / tstate);

        double value = 0;

        switch (state)
        {
        case 0: value = pow((t - tstate)/tstate, 2) - 1; break;
        case 1: value = -1; break;
        case 2: value = pow((t - (2*tstate))/tstate, 2) - 1; break;
        case 3: value = 1 - pow(((t - (4*tstate))/tstate), 2); break;
        case 4: value = 1; break;
        case 5: value = 1 - pow((t - (5*tstate))/tstate, 2); break;
        default: throw std::runtime_error("Unknown ULF State!");
        }

        return this->amp_ * value;
    }
};

namespace Runtime
{
    [[nodiscard]]
    std::expected<ULFWaveform, std::error_code>
    inline MakeULFWaveform(const Config::ULFWaveformConfig& config)
    {
        return ULFWaveform(config.period, config.amp, config.start, config.end);
    }
}

#endif //FIBERMODELING_ULFWAVEFORM_H
