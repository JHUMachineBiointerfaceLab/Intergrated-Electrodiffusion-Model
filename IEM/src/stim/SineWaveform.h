//
// Created by kopal on 6/5/2026.
//

#ifndef FIBERMODELING_COSINEWAVEFORM_H
#define FIBERMODELING_COSINEWAVEFORM_H

#include "PeriodicWaveform.h"

#include <rfl.hpp>

namespace Config
{
    struct SineWaveformConfig
    {
        using Tag = rfl::Literal<"sine">;

        double frequency;
        double width;
        double amplitude;

        rfl::DefaultVal<double> delay = 0.0;
        rfl::DefaultVal<double> half = false;
    };
}

class SineWaveform : public PeriodicWaveform
{

private:
    double width_;      /// Full width/period of a single cycle
    double amplitude_;  /// Maximum value of the stimulation
    double delay_;      /// Time from the start of a period to the start of the stimulation
    bool half_;         /// If true, only apply half the cycle (not charge balanced)

public:
    SineWaveform(double frequency, double width, double amplitude, double delay, bool half)
        : PeriodicWaveform(1000.0/frequency),
          width_(width), amplitude_(amplitude), delay_(delay), half_(half) {};

    double value(double t) override
    {
        if (t < delay_) return 0;
        t -= delay_;

        double end_t;
        if (half_)  end_t = width_ / 2;
        else        end_t = width_;

        if (t > end_t) return 0;

        return amplitude_ * sin(2 * 3.1415926 * (t / width_));
    }
};

namespace Runtime
{
    [[nodiscard]]
    std::expected<SineWaveform, std::error_code>
    inline MakeSineWaveform(const Config::SineWaveformConfig& config)
    {
        return SineWaveform(
            config.frequency,
            config.width,
            config.amplitude,
            config.delay.get(),
            config.half.get()
        );
    }
}

#endif //FIBERMODELING_COSINEWAVEFORM_H
