//
// Created by kopal on 6/5/2026.
//

#ifndef FIBERMODELING_ISTIMDEVICE_H
#define FIBERMODELING_ISTIMDEVICE_H

#include <vector>

#include "definitions.h"

class IStimElectrode
{

public:

    virtual ~IStimElectrode() = default;

    /**
     * Electrodes control the amount of current passing through them
     * This is translated to a voltage at the surface of the axon based
     * on the resistivity of the extracellular space (rho_e) and the relative location
     * Ve = I_stim * rho_e / (4 * PI * r)
     * I_stim is independent of the type of electrode (neglecting charge density)
     * We calculate the rest of the equation here, for each compartment, so that
     * Ve can be calculated by the `Stimulation` class
     */
    virtual std::vector<double> resistance(const allParameters& p) = 0;

};

#endif //FIBERMODELING_ISTIMDEVICE_H
