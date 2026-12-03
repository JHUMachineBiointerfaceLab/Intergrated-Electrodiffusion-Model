//
// Created by kopal on 6/5/2026.
//

#ifndef FIBERMODELING_STIMULATION_H
#define FIBERMODELING_STIMULATION_H

#include <memory>
#include <utility>

#include "definitions.h"
#include "IStimElectrode.h"
#include "IStimWaveform.h"
#include "Electrodes.h"
#include "Waveforms.h"
#include "policies/ILoggerPolicy.h"

#include <rfl.hpp>

namespace Config
{
    struct StimulationConfig
    {
        ElectrodeConfig electrode;
        WaveformConfig waveform;

        std::optional<std::vector<std::string>> log;
    };
}

class Stimulation : public ILoggerPolicy
{
private:
    std::unique_ptr<IStimElectrode> electrode_;
    std::unique_ptr<IStimWaveform> waveform_;

    std::vector<double> resistance_;    /// Effective resistance (kOhms) from the electrode to each compartment

    bool active_ = false;

public:
    Stimulation(std::unique_ptr<IStimElectrode> electrode, std::unique_ptr<IStimWaveform> waveform, const allParameters &p);

    void stim(double t, allVariables &vars, allParameters &params);

    void push(double time, allVariables &vars) override;
    bool active() override;
};

namespace Runtime
{
    [[nodiscard]]
    std::expected<Stimulation, std::error_code>
    inline MakeStimulation(const Config::StimulationConfig& config, const allParameters& p)
    {
        auto exp_wf = MakeWaveform(config.waveform, p);
        if (!exp_wf.has_value()) return std::unexpected(exp_wf.error());

        auto exp_elec = MakeElectrode(config.electrode, p);
        if (!exp_elec.has_value()) return std::unexpected(exp_elec.error());

        return Stimulation(std::move(exp_elec.value()), std::move(exp_wf.value()), p);
    }
}

#endif //FIBERMODELING_STIMULATION_H
