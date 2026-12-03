//
// Created by kopal on 7/14/2026.
//

#ifndef FIBERMODELING_BIPHASICWAVEFORM_H
#define FIBERMODELING_BIPHASICWAVEFORM_H

#include <rfl.hpp>



#include "PeriodicWaveform.h"

namespace Config
{
    struct BiphasicWaveformConfig
    {
        using Tag = rfl::Literal<"biphasic">;

        double frequency;
        double delay;
        double first_amp;
        double first_period;
        double ipi;
        double second_amp;
        double second_period;
    };
}

class BiphasicWaveform : public PeriodicWaveform
{
private:
    double delay_;          /// Time between the start of the period and the onset of the first pulse
    double first_amp_;      /// Current amplitude during the first phase
    double first_period_;   /// Duration (msec) of the first phase
    double ipi_;            /// Duration (msec) of the inter pulse interval, when the output is zero
    double second_amp_;     /// Current amplitude during the second phase
    double second_period_;  /// Duration (msec) of the second phase

public:
    BiphasicWaveform(double frequency, double delay, double first_amp, double first_period, double ipi, double second_amp, double second_period)
        : PeriodicWaveform(1000.0/frequency),
          delay_(delay),
          first_amp_(first_amp), first_period_(first_period),
          ipi_(ipi),
          second_amp_(second_amp), second_period_(second_period) {}

protected:

    double value(double t) override
    {
        if (t < delay_)
        {
            return 0;
        }
        else if (t < (delay_ + first_period_))
        {
            return first_amp_;
        }
        else if (t < (delay_ + first_period_ + ipi_))
        {
            return 0;
        }
        else if (t < (delay_ + first_period_ + ipi_ + second_period_))
        {
            return second_amp_;
        }
        else
        {
            return 0;
        }
    }

};

namespace Runtime
{
    [[nodiscard]]
    std::expected<BiphasicWaveform, std::error_code>
    inline MakeBiphasicWaveform(const Config::BiphasicWaveformConfig& config)
    {
        return BiphasicWaveform(
            config.frequency,
            config.delay,
            config.first_amp,
            config.first_period,
            config.ipi,
            config.second_amp,
            config.second_period
        );
    }
}

#endif //FIBERMODELING_BIPHASICWAVEFORM_H
