//
// Created by kopal on 6/5/2026.
//

#include "Stimulation.h"

#include "BiphasicWaveform.h"
#include "CuffElectrode.h"
#include "PointElectrode.h"
#include "SineWaveform.h"
#include "DCWaveform.h"
#include "ULFWaveform.h"

Stimulation::Stimulation(std::unique_ptr<IStimElectrode> electrode, std::unique_ptr<IStimWaveform> waveform, const allParameters &p)
    : electrode_(std::move(electrode)), waveform_(std::move(waveform)), resistance_(electrode_->resistance(p))
{}

void Stimulation::stim(double t, allVariables& vars, allParameters& params)
{
    double current = this->waveform_->current(t, vars);     // uA

    for (size_t i = 0; i < params.fiber.C; i++)
    {
        vars.Ve[1][i] += current * this->resistance_[i];         // uA * kOhm --> mV
    }

    this->active_ = current != 0;
}

void Stimulation::push(double time, allVariables &vars) {}

bool Stimulation::active()
{
    return this->active_;
}
