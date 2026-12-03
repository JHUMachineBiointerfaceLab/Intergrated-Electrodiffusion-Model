//
// Created by kopal on 6/18/2026.
//

#ifndef FIBERMODELING_LEAK_H
#define FIBERMODELING_LEAK_H

#include "IonChannels/Utils.h"

#include <zpp_bits.h>

struct allParameters;
struct IonChannels;
struct allVariables;

struct LeakParams: IIonChParams
{
    Eigen::VectorXd gL_Na;
    Eigen::VectorXd gL_K;

    constexpr static auto serialize(auto& archive, auto& self)
    {
        return archive(
            static_cast<IIonChParams&>(self),
            self.gL_Na,
            self.gL_K
        );
    }
};

struct LeakVars
{
    LeakParams leak;
};

std::tuple<double, double, double, double> calculate_leak_g(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
void leak_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
void leak_fx(allParameters* paramsPtr, allVariables* varsPtr);

#endif //FIBERMODELING_LEAK_H
