//
// Created by kopal on 6/8/2026.
//

#ifndef FIBERMODELING_APINJECTION_H
#define FIBERMODELING_APINJECTION_H

#include <spdlog/spdlog.h>
#include <rfl.hpp>

#include "ILoggerPolicy.h"
#include "IStimWaveform.h"
#include "ConfigUtils.h"
#include "Electrodes.h"
#include "Waveforms.h"

namespace Config
{

    struct APInjectionConfig
    {
        InjectionPosition x;
        WaveformConfig waveform;

        std::optional<std::vector<std::string>> log;

        rfl::DefaultVal<double> log_timeout = 10.0;
        rfl::DefaultVal<double> refractory = 5.0;
    };
}

class APInjection : public ILoggerPolicy
{
    int c_;

    std::unique_ptr<IStimWaveform> waveform_;
    bool log_active_ = false;
    double log_timeout_;
    double log_start_ = 0;
    double log_stop_ = 0;

    double refractory_period_ = 5.0;

    enum class APInjState
    {
        STIMULATING,    // Iinj is set to `waveform_->current()`. Also the idle state
        PROPAGATING,    // AP is propagating, and we're waiting to see when it stops
        FINISHING,      // Last NR is doing the AP, and we'll stop logging once the refractory period is over
    };

    APInjState state_ = APInjState::STIMULATING;

public:

    APInjection(int c, std::unique_ptr<IStimWaveform> waveform, double log_timeout, double refractory_period)
    : c_(c), waveform_(std::move(waveform)), log_timeout_(log_timeout), refractory_period_(refractory_period)
    {};

    ~APInjection() override {};

    void inject(double t, allParameters &p, allVariables &vars)
    {
        p.injstim.c = c_;
        vars.Iinj[1] = 0;

        double current = this->waveform_->current(t, vars);
        vars.Iinj[1] = current;

        if (this->state_ == APInjState::STIMULATING)
        {
            if (current != 0)
            {
                spdlog::info("[APInjection] Started Injection @ {}, {}", c_, t);
                this->state_ = APInjState::PROPAGATING;
                this->log_active_ = true;
                this->log_start_ = t;
            }
        }
        else if (this->state_ == APInjState::PROPAGATING)
        {
            if (t > (log_start_ + log_timeout_))
            {
                log_active_ = false;
                spdlog::error("[APInjection] Timeout while waiting for AP to finish propagating");

                state_ = APInjState::STIMULATING;
            }
            else
            {
                const int pat = (p.fiber.fiberType == "A") ? NR : CC;

                // Find the last compartment
                size_t nr_idx = 0;
                for (size_t ii = p.fiber.C - 1; ii > 0; ii--)
                {
                    if (p.fiber.axonpat[ii] == pat)
                    {
                        nr_idx = ii;
                        break;
                    }
                }

                // Monitor for when the AP stops conducting
                // Currently somthing super simple
                // - just wait for the last node to cross a threshold
                // TODO: consider making this smarter
                if (vars.V[1][nr_idx] > -10)
                {
                    spdlog::info("[APInjection] Injection finished successfully");
                    log_stop_ = t + this->refractory_period_;
                    state_ = APInjState::FINISHING;
                }
            }
        }
        else if (this->state_ == APInjState::FINISHING)
        {
            if (t > this->log_stop_)
            {
                log_active_ = false;
                state_ = APInjState::STIMULATING;
            }
        }
    }

    void push(double time, allVariables& vars) override {};

    bool active() override
    {
        return this->log_active_;
    }
};

namespace Runtime
{
    [[nodiscard]]
    inline std::expected<std::unique_ptr<APInjection>, std::error_code>
    MakeAPInjection(const Config::APInjectionConfig& config, const allParameters& p)
    {
        auto cid = Config::SnapToNode(Config::ResolvePosition(config.x, p), p);

        auto exp_waveform = MakeWaveform(config.waveform, p);
        if (!exp_waveform) return std::unexpected(exp_waveform.error());

        return std::make_unique<APInjection>(cid, std::move(exp_waveform.value()), config.log_timeout.get(), config.refractory.get());
    }
}

#endif //FIBERMODELING_APINJECTION_H
