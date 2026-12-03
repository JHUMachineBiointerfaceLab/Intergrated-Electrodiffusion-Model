//
// Created by kopal on 6/5/2026.
//

#ifndef FIBERMODELING_PERIODICWAVEFORM_H
#define FIBERMODELING_PERIODICWAVEFORM_H

#include "IStimWaveform.h"

class PeriodicWaveform : public IStimWaveform
{

public:
    PeriodicWaveform(double period) : period_(period) {};

    double current(double t, allVariables &state) override
    {
        return this->value(std::fmod(t, this->period_));
    };

protected:
    double period_;
    virtual double value(double t) = 0;

};

#endif //FIBERMODELING_PERIODICWAVEFORM_H
