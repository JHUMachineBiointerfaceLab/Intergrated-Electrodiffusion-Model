//
// Created by kopal on 7/21/2026.
//

#ifndef FIBERMODELING_WAVEFORMS_H
#define FIBERMODELING_WAVEFORMS_H

#include "DCWaveform.h"
#include "BiphasicWaveform.h"
#include "SineWaveform.h"
#include "CurrentClampWaveform.h"
#include "ULFWaveform.h"

#include <rfl.hpp>

namespace Config
{
    using WaveformConfig =
    rfl::TaggedUnion<"type",
                        DCWaveformConfig,
                        BiphasicWaveformConfig,
                        SineWaveformConfig,
                        CurrentClampWaveformConfig,
                        ULFWaveformConfig>;
}

namespace Runtime
{
    [[nodiscard]]
    std::expected<std::unique_ptr<IStimWaveform>, std::error_code>
    inline MakeWaveform(const Config::WaveformConfig& config, const allParameters& p)
    {
        std::unique_ptr<IStimWaveform> waveform = nullptr;
        const auto waveform_visitor = Config::overloaded
        {
            [&waveform](const Config::DCWaveformConfig& dc_config)
            {
                auto wf = MakeDCWaveform(dc_config);
                if (wf.has_value()) waveform = std::make_unique<DCWaveform>(wf.value());
            },
            [&waveform](const Config::BiphasicWaveformConfig& wf_config)
            {
                auto wf = MakeBiphasicWaveform(wf_config);
                if (wf.has_value()) waveform = std::make_unique<BiphasicWaveform>(wf.value());
            },
            [&waveform](const Config::SineWaveformConfig& sine_config)
            {
                auto wf = MakeSineWaveform(sine_config);
                if (wf.has_value()) waveform = std::make_unique<SineWaveform>(wf.value());
            },
            [&waveform, p](const Config::CurrentClampWaveformConfig& current_clamp_config)
            {
                auto wf = MakeCurrentClampWaveform(current_clamp_config, p);
                if (wf.has_value()) waveform = std::make_unique<CurrentClampWaveform>(wf.value());
            },
            [&waveform](const Config::ULFWaveformConfig& ul_config)
            {
                auto wf = MakeULFWaveform(ul_config);
                if (wf.has_value()) waveform = std::make_unique<ULFWaveform>(wf.value());
            }
        };
        rfl::visit(waveform_visitor, config);
        return waveform;
    }
}

#endif //FIBERMODELING_WAVEFORMS_H
