//
// Created by kopal on 6/18/2026.
//

#ifndef FIBERMODELING_MIRZ_H
#define FIBERMODELING_MIRZ_H

#include "Utils.h"

#include <vector>

struct allParameters;
struct IonChannels;
struct allVariables;

namespace MIRZ
{

    struct FastNaParams: IIonChParams
    {
        Eigen::VectorXd m;
        Eigen::VectorXd h;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.m,
                self.h
            );
        }
    };

    struct PersistentNaParams: IIonChParams
    {
        Eigen::VectorXd p;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.p
            );
        }
    };

    struct SlowKParams: IIonChParams
    {
        Eigen::VectorXd s;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.s
            );
        }
    };

    struct NaKPumpParams: IIonChParams
    {
        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self)
            );
        }
    };

    struct AllVars
    {
        FastNaParams fastNa;
        PersistentNaParams persistentNa;
        SlowKParams slowK;
        NaKPumpParams pump;
    };

    void FastNa_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void FastNa_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void Nap_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void Nap_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void Kslow_init(allParameters* params, IonChannels* ionChannels);
    void Kslow_fx(allParameters * params, allVariables * vars);

    void NaKpump_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void NaKpump_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void INIT(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void FX(allParameters* paramsPtr, allVariables* varsPtr);
    std::vector<IIonChParams*> LS(IonChannels* ionChannels);
} // Mirzakhalili

#endif //FIBERMODELING_MIRZ_H
