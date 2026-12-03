//
// Created by kopal on 6/29/2026.
//

#ifndef FIBERMODELING_TIGER_H
#define FIBERMODELING_TIGER_H

#include "IonChannels/Utils.h"

struct allParameters;
struct IonChannels;
struct allVariables;

namespace TIGER
{

    struct Nav1x7Params: IIonChParams
    {
        Eigen::VectorXd m;
        Eigen::VectorXd h;
        Eigen::VectorXd s;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.m,
                self.h,
                self.s
            );
        }
    };

    struct Nav1x8Params: IIonChParams
    {
        Eigen::VectorXd m;
        Eigen::VectorXd h;
        Eigen::VectorXd s;
        Eigen::VectorXd u;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.m,
                self.h,
                self.s,
                self.u
            );
        }
    };

    struct Nav1x9Params: IIonChParams
    {
        Eigen::VectorXd m;
        Eigen::VectorXd h;
        Eigen::VectorXd s;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.m,
                self.h,
                self.s
            );
        }
    };

    struct KdrParams: IIonChParams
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

    struct KMParams: IIonChParams
    {
        Eigen::VectorXd ns;
        Eigen::VectorXd nf;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.ns,
                self.nf
            );
        }
    };

    struct KAParams: IIonChParams
    {
        Eigen::VectorXd n;
        Eigen::VectorXd h;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.n,
                self.h
            );
        }
    };

    struct KNaParams: IIonChParams
    {
        Eigen::VectorXd w;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.w
            );
        }
    };

    struct HCNParams: IIonChParams
    {
        Eigen::VectorXd ns;
        Eigen::VectorXd nf;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.ns,
                self.nf
            );
        }
    };

    struct NaKPumpParams: IIonChParams
    {
        double extra_iK = 0;
        double extra_iNa = 0;

        constexpr static auto serialize(auto& archive, auto& self)
        {
            return archive(
                static_cast<IIonChParams&>(self),
                self.extra_iK,
                self.extra_iNa
            );
        }
    };

    struct AllVars
    {
        Nav1x7Params nav1x7;    /// Good, Pelot -> nattxs
        Nav1x8Params nav1x8;    /// Good, Pelot -> DNav18
        Nav1x9Params nav1x9;    /// Good, Pelot -> Nav1p9
        KdrParams kdr;  /// Good, Pelot -> kdrTiger
        KMParams km;    /// Good, Pelot -> ks
        KAParams ka;    /// Good, Pelot -> kf
        KNaParams kna;  /// Good, Pelot -> kna
        HCNParams hcn;  /// Good, Pelot -> h
        NaKPumpParams pump;
    };

    void Nav1x7_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void Nav1x7_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void Nav1x8_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void Nav1x8_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void Nav1x9_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void Nav1x9_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void Kdr_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void Kdr_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void KM_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void KM_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void KA_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void KA_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void KNa_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void KNa_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void HCN_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void HCN_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void NaKpump_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void NaKpump_fx(allParameters* paramsPtr, allVariables* varsPtr);

    void INIT(allParameters* paramsPtr, IonChannels* ionChannelsPtr);
    void FX(allParameters* paramsPtr, allVariables* varsPtr);
    std::vector<IIonChParams*> LS(IonChannels* ionChannels);
}


#endif //FIBERMODELING_TIGER_H
