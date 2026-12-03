//
// Created by kopal on 6/5/2026.
//

#ifndef FIBERMODELING_ISTIMELECTRODE_H
#define FIBERMODELING_ISTIMELECTRODE_H

#include "definitions.h"

class IStimWaveform
{

public:

    virtual ~IStimWaveform() = default;

    virtual double current(double t, allVariables &state) = 0;

};

#endif //FIBERMODELING_ISTIMELECTRODE_H
