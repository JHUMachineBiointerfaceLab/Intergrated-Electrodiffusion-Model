//
// Created by kopal on 6/18/2026.
//

#include "MRG02.h"

#include "definitions.h"

namespace MRG02
{
    void FastNa_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr) {

        double tempm, temph, tempg;

        FastNaParams& vars = ionChannelsPtr->mrg.fastNa;

        vars.m.setConstant(paramsPtr->fiber.C, 0);
        vars.h.setConstant(paramsPtr->fiber.C, 0);
        vars.GNa.setConstant(paramsPtr->fiber.C, 0);
        vars.GK.setConstant(paramsPtr->fiber.C, 0);
        vars.INa.setConstant(paramsPtr->fiber.C, 0);
        vars.IK.setConstant(paramsPtr->fiber.C, 0);

        for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
            if (ENABLED()) {
                double V = paramsPtr->fiber.Vr;

                // double am = 6.57 * vtrap(V + 20.4, -1.0 / 10.3);
                // double bm = -0.304 * vtrap(V + 25.7, 1.0 / 9.16);
                double am = 1.86 * vtrap(V + 21.4, -1.0 / 10.3);
                double bm = -0.086 * vtrap(V + 25.7, 1.0 / 9.16);
                tempm = am / (am + bm);

                double ah = -0.062 * vtrap(V + 114.0, 1.0 / 11.0);
                double bh = 2.3 / (1 + exp(-(V + 31.8) / 13.4));
                temph = ah / (ah + bh);

                tempg = vars.gbar * pow(tempm, 3) * temph;

                vars.m[ i ] = tempm;
                vars.h[ i ] = temph;
                vars.GNa[ i ] = tempg;
            }
        }

    }

    void FastNa_fx(allParameters* paramsPtr, allVariables* varsPtr) {

        double am, bm, tm, minf, dm;
        double ah, bh, th, hinf, dh;

        FastNaParams& vars = varsPtr->ionChannels.mrg.fastNa;

	    const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

        for (int i = 0; i < paramsPtr->fiber.C; i++) {

            double V = VHalf[i];

            if (ENABLED()) {
                double mQ10 = paramsPtr->channels.Q10.Nav1x6m;
                double hQ10 = paramsPtr->channels.Q10.Nav1x6h;

                am = 1.86 * vtrap(V + 21.4, -1.0 / 10.3);
                bm = -0.086 * vtrap(V + 25.7, 1.0 / 9.16);
                tm = 1 / (mQ10 * (am + bm));
                minf = am / (am + bm);
                dm = paramsPtr->t.dt * (minf - vars.m[i]) / tm;
                vars.m[i] += dm;

                ah = -0.062 * vtrap(V + 114.0, 1.0 / 11.0);
                bh = 2.3 / (1 + exp(-(V + 31.8) / 13.4));
                th = 1 / (hQ10*(ah + bh));
                hinf = ah / (ah + bh);
                dh = paramsPtr->t.dt * (hinf - vars.h[i]) / th;
                vars.h[i] += dh;

                vars.GNa[i] = vars.gbar * pow(vars.m[i], 3) * vars.h[i];
            }
            else {
                vars.GNa[i] = 0;
                vars.m[i] = 0;
                vars.h[i] = 0;
            }
        }
    }

    void Nap_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
    {
        PersistentNaParams& vars = ionChannelsPtr->mrg.persistentNa;

        double V = paramsPtr->fiber.Vr;

        // double am = 0.0353 * vtrap(V + 27.0, -1.0 / 10.2);
        // double bm = -0.000883 * vtrap(V + 34.0, 1.0 / 10.0);
        double am = 0.01 * vtrap(V + 27.0, -1/10.2);
        double bm = -0.0025 * vtrap(V + 34.0, 1/10.0);

        double m_inf = am / (am + bm);
        double g_nap = vars.gbar * pow(m_inf, 3);

        vars.p.setConstant(paramsPtr->fiber.C, 0);
        vars.GNa.setConstant(paramsPtr->fiber.C, 0);
        vars.GK.setConstant(paramsPtr->fiber.C, 0);
        vars.INa.setConstant(paramsPtr->fiber.C, 0);
        vars.IK.setConstant(paramsPtr->fiber.C, 0);

        for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
            if (ENABLED()) {
                vars.p[ i ] = m_inf;
                vars.GNa[ i ] = g_nap;
            }
        }
    }

    void Nap_fx(allParameters* paramsPtr, allVariables* varsPtr)
    {
        PersistentNaParams& vars = varsPtr->ionChannels.mrg.persistentNa;

	    const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

        for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {

            if (ENABLED()) {

                double V = VHalf[i];

                double Q10 = paramsPtr->channels.Q10.Nap;

                double ap = 0.01 * vtrap(V + 27.0, -1/10.2);
                double bp = -0.00025 * vtrap(V + 34.0, 1/10.0);

                double p_tau = 1 / (ap + bp);
                double p_inf = ap / (Q10*(ap + bp));

                double dp = paramsPtr->t.dt * (p_inf - vars.p[ i ]) / p_tau;
                vars.p[i] += dp;

                vars.GNa[i] = vars.gbar * pow(vars.p[i], 3);
            }
            else {
                vars.GNa[ i ] = 0;
                vars.p[ i ] = 0;
            }
        }
    }

    void Kslow_init(allParameters* paramsPtr, IonChannels* ionChannels) {

        SlowKParams& vars = ionChannels->mrg.slowK;

        double V = paramsPtr->fiber.Vr;
        double v2 = V - (-80);

        // double a = 0.3 / (1 + exp(-(V + 53.0)/5.0));
        // double b = 0.03 / (1 + exp(-(V + 90.0)));
        double a = 0.3 / (1 + exp(-(v2 - 27.0)/5.0));
        double b = 0.03 / (1 - exp(-(v2 + 10.0)));

        double s_inf = a / (a + b);
        double g_slow = vars.gbar * s_inf;

        vars.s.setConstant(paramsPtr->fiber.C, 0);
        vars.GNa.setConstant(paramsPtr->fiber.C, 0);
        vars.GK.setConstant(paramsPtr->fiber.C, 0);
        vars.INa.setConstant(paramsPtr->fiber.C, 0);
        vars.IK.setConstant(paramsPtr->fiber.C, 0);

        for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
            if (ENABLED()) {
                vars.s[ i ] = s_inf;
                vars.GK[ i ] = g_slow;
            }
        }
    }


    void Kslow_fx(allParameters* paramsPtr, allVariables* varsPtr) {

        SlowKParams& vars = varsPtr->ionChannels.mrg.slowK;

	    const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

        for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {

            if (ENABLED()) {
    			double V = VHalf[i];
                double v2 = V - (-80);

                double a = 0.3 / (1 + exp(-(v2 - 27.0)/5.0));
                double b = 0.03 / (1 - exp(-(v2 + 10.0)));

                double Q10 = paramsPtr->channels.Q10.Kslow;

                double s_inf = a / (a + b);
                double s_tau = 1 / (Q10*(a + b));

                double ds = paramsPtr->t.dt * (s_inf - vars.s[i]) / s_tau;
                vars.s[i] += ds;

                vars.GK[ i ] = vars.gbar * vars.s[i];
            }
            else {
                vars.GK[i] = 0;
                vars.s[i] = 0;
            }
        }
    }

    void KFast_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
    {
        FastKParams& vars = ionChannelsPtr->mrg.fastK;

        vars.n.setConstant(paramsPtr->fiber.C, 0);
        vars.GNa.setConstant(paramsPtr->fiber.C, 0);
        vars.GK.setConstant(paramsPtr->fiber.C, 0);
        vars.INa.setConstant(paramsPtr->fiber.C, 0);
        vars.IK.setConstant(paramsPtr->fiber.C, 0);

        double V = paramsPtr->fiber.Vr;

        double a = 0.0462 * vtrap(V + 83.2, -1.0 / 1.1);
        double b = -0.0824 * vtrap(V + 66.0, 1.0 / 10.5);

        double n_inf = a / (a + b);
        double gK = vars.gbar * pow(n_inf, 4);

        for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
            if (ENABLED()) {
                vars.GK[i] = gK;
                vars.n[i] = n_inf;
            }
        }
    }

    void KFast_fx(allParameters* paramsPtr, allVariables* varsPtr)
    {
        FastKParams& vars = varsPtr->ionChannels.mrg.fastK;

	    const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

        double Q10 = paramsPtr->channels.Q10.Kfast;

        for (int i = 0; i < paramsPtr->fiber.C; i++)
        {
            if (ENABLED())
            {
			    double V = VHalf[i];

                double a = 0.0462 * vtrap(V + 83.2, -1.0 / 1.1);
                double b = -0.0824 * vtrap(V + 66.0, 1.0 / 10.5);

                double n_inf = a / (a + b);
                double n_tau = 1 / (Q10*(a + b));

                vars.n[i] += paramsPtr->t.dt * (n_inf - vars.n[i]) / n_tau;

                vars.GK[i] = vars.gbar * pow(vars.n[i], 4);
            }
            else
            {
                vars.GK[i] = 0;
                vars.n[i] = 0;
            }
        }
    }

    void INIT(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
    {
        FastNa_init(paramsPtr, ionChannelsPtr);
        Nap_init(paramsPtr, ionChannelsPtr);
        Kslow_init(paramsPtr, ionChannelsPtr);
        KFast_init(paramsPtr, ionChannelsPtr);
    }

    void FX(allParameters* paramsPtr, allVariables* varsPtr)
    {
        if (varsPtr->ionChannels.mrg.fastNa.isEnabled()) FastNa_fx(paramsPtr, varsPtr);
        if (varsPtr->ionChannels.mrg.persistentNa.isEnabled()) Nap_fx(paramsPtr, varsPtr);
        if (varsPtr->ionChannels.mrg.slowK.isEnabled()) Kslow_fx(paramsPtr, varsPtr);
        if (varsPtr->ionChannels.mrg.fastK.isEnabled()) KFast_fx(paramsPtr, varsPtr);
    }

    std::vector<IIonChParams*> LS(IonChannels* ionChannels)
    {
        auto all = std::vector<IIonChParams*>({
            &ionChannels->mrg.fastNa,
            &ionChannels->mrg.persistentNa,
            &ionChannels->mrg.slowK,
            &ionChannels->mrg.fastK,
        });

        std::erase_if(all, [](auto* ch) { return !ch->isEnabled(); });

        return all;
    }
}