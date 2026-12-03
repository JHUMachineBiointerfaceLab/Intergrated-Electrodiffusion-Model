//
// Created by kopal on 6/18/2026.
//

#ifndef FIBERMODELING_BELLINGER_H
#define FIBERMODELING_BELLINGER_H

#include "IonChannels/Utils.h"

struct allParameters;
struct IonChannels;
struct allVariables;

namespace BELLINGER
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

    struct FastKParams: IIonChParams
    {
        Eigen::VectorXd n;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.n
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
        FastKParams fastK;
        NaKPumpParams pump;
    };

    void FastNa_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void FastNa_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void Nap_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void Nap_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void Kslow_init(allParameters* params, IonChannels* ionChannels);
    void Kslow_fx(allParameters * params, allVariables * vars);

    void KFast_init(allParameters* params, IonChannels* ionChannels);
    void KFast_fx(allParameters * params, allVariables * vars);

    void NaKPump_init(allParameters* params, IonChannels* ionChannels);
    void NaKPump_fx(allParameters * params, allVariables * vars);

    void INIT(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void FX(allParameters* paramsPtr, allVariables* varsPtr);
    std::vector<IIonChParams*> LS(IonChannels* ionChannels);

} // BELLINGER

#endif //FIBERMODELING_BELLINGER_H
