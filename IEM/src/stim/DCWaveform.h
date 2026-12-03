//
// Created by kopal on 6/5/2026.
//

#ifndef FIBERMODELING_DCWAVEFORM_H
#define FIBERMODELING_DCWAVEFORM_H

#include "IStimWaveform.h"

#include <rfl.hpp>

namespace Config
{
    struct DCWaveformConfig
    {
        using Tag = rfl::Literal<"DC">;

        double amp;
        std::optional<double> start;
        std::optional<double> end;
    };
}

class DCWaveform : public IStimWaveform
{
    double amp_;
    std::optional<double> start_, end_;

public:
    DCWaveform(double amp, std::optional<double> start, std::optional<double> end) : amp_(amp), start_(start), end_(end) {};

    double current(double t, allVariables& state) override
    {
        bool active = true;
        if (start_ != std::nullopt) active &= t > start_;
        if (end_ != std::nullopt)   active &= t < end_;

        if (active)
            return amp_;
        else
            return 0;
    }
};

namespace Runtime
{
    [[nodiscard]]
    std::expected<DCWaveform, std::error_code>
    inline MakeDCWaveform(const Config::DCWaveformConfig& config)
    {
        return DCWaveform(config.amp, config.start, config.end);
    }
}

#endif //FIBERMODELING_DCWAVEFORM_H
