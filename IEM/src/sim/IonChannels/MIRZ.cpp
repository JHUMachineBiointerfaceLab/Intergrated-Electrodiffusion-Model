//
// Created by kopal on 6/18/2026.
//

#include "MIRZ.h"

#include "definitions.h"

namespace MIRZ
{

void FastNa_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr) {

	double tempm, temph, tempg;

	FastNaParams& vars = ionChannelsPtr->mirz.fastNa;

	vars.m.setConstant(paramsPtr->fiber.C, 0);
	vars.h.setConstant(paramsPtr->fiber.C, 0);
	vars.GNa.setConstant(paramsPtr->fiber.C, 0);
	vars.GK.setConstant(paramsPtr->fiber.C, 0);
	vars.INa.setConstant(paramsPtr->fiber.C, 0);
	vars.IK.setConstant(paramsPtr->fiber.C, 0);

	for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
		if (ENABLED()) {
			double V = paramsPtr->fiber.V0[ i ];

			double am = 1.85 * vtrap(V + 21.4, -1.0 / 10.3);
			double bm = -0.076 * vtrap(V + 25.7, 1.0 / 9.16);
			tempm = am / (am + bm);

			double ah = -0.034 * vtrap(V + 112.0, 1.0 / 11.0);
			double bh = 2.3 / (1 + exp(-(V + 28.8) / 13.6));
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

	FastNaParams& vars = varsPtr->ionChannels.mirz.fastNa;

	const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

	for (int i = 0; i < paramsPtr->fiber.C; i++) {

		double V = VHalf[i];

		if (ENABLED()) {
			double mQ10 = paramsPtr->channels.Q10.Nav1x6m;
			double hQ10 = paramsPtr->channels.Q10.Nav1x6h;

			am = 1.85 * vtrap(V + 21.4, -1.0 / 10.3);
			bm = -0.076 * vtrap(V + 25.7, 1.0 / 9.16);
			tm = 1 / (mQ10 * (am + bm));
			minf = am / (am + bm);
			dm = paramsPtr->t.dt * (minf - vars.m[i]) / tm;
			vars.m[i] += dm;

			ah = -0.034 * vtrap(V + 112.0, 1.0 / 11.0);
			bh = 2.3 / (1 + exp(-(V + 28.8) / 13.6));
			th = 1 / (hQ10 * (ah + bh));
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
	PersistentNaParams& vars = ionChannelsPtr->mirz.persistentNa;

	double V = paramsPtr->fiber.Vr;

	double am = 0.03 * vtrap(V + 23.0, -1.0 / 10.2);
	double bm = -0.00019 * vtrap(V + 38.0, 1.0 / 10.0);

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
	PersistentNaParams& vars = varsPtr->ionChannels.mirz.persistentNa;

	const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

	for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {

		if (ENABLED()) {

			double V = VHalf[i];
			double Q10 = paramsPtr->channels.Q10.Nap;

			double ap = 0.03 * vtrap(V + 23.0, -1.0 / 10.2);
			double bp = -0.00019 * vtrap(V + 38.0, 1.0 / 10.0);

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

	SlowKParams& vars = ionChannels->mirz.slowK;

	double V = paramsPtr->fiber.Vr;

	double a = 0.0138 * vtrap(V + 14.0, -1 / 9.4);
	double b = -0.000138 * vtrap(V + 56.0, 1);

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
		else {
			vars.GK[ i ] = 0;
		}

	}
}


void Kslow_fx(allParameters* paramsPtr, allVariables* varsPtr) {

	SlowKParams& vars = varsPtr->ionChannels.mirz.slowK;

	const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

	for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {

		if (ENABLED()) {

			double V = VHalf[i];

			double a = 0.0138 * vtrap(V + 14, -1 / 9.4);
			double b = -0.000138 * vtrap(V + 56, 1);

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

void NaKpump_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
{
	NaKPumpParams& vars = ionChannelsPtr->mirz.pump;

	double cubedenom = 1 / ((paramsPtr->fiber.Nai0 + 8) * (paramsPtr->fiber.Nai0 + 8) * (paramsPtr->fiber.Nai0 + 8));
	double tempiK = -vars.gbar / ((1 + 1 / paramsPtr->fiber.Kp0) * (1 + 1 / paramsPtr->fiber.Kp0)) * (1.62 / (1 + 300.7630 * cubedenom) + 1 / (1 + 308915.776 * cubedenom));
	double tempiNa = -1.5 * tempiK;

	vars.GNa.setConstant(paramsPtr->fiber.C, 0);
	vars.GK.setConstant(paramsPtr->fiber.C, 0);
	vars.INa.setConstant(paramsPtr->fiber.C, 0);
	vars.IK.setConstant(paramsPtr->fiber.C, 0);

	for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
		if (ENABLED()) {
			if ( paramsPtr->opts.enablePumpNa ) {
				vars.INa[i] = tempiNa;
			}
			if ( paramsPtr->opts.enablePumpK ) {
				vars.IK[i] = tempiK;
			}
		}
	}
};

void NaKpump_fx(allParameters* paramsPtr, allVariables* varsPtr) {
	NaKPumpParams& vars = varsPtr->ionChannels.mirz.pump;

	vars.GNa.setConstant(paramsPtr->fiber.C, 0);
	vars.GK.setConstant(paramsPtr->fiber.C, 0);
	vars.INa.setConstant(paramsPtr->fiber.C, 0);
	vars.IK.setConstant(paramsPtr->fiber.C, 0);

	for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
		if (ENABLED()) {

			double cubedenom = 1 / pow(varsPtr->Nai[i] + 8, 3);
			double tempiK = -vars.gbar / ((1 + 1 / varsPtr->Kp[i]) * (1 + 1 / varsPtr->Kp[i])) * (1.62 / (1 + 300.7630 * cubedenom) + 1 / (1 + 308915.776 * cubedenom));
			double tempiNa = -1.5 * tempiK;

			if ( paramsPtr->opts.enablePumpNa ) {
				vars.INa[i] = tempiNa;
			}
			if ( paramsPtr->opts.enablePumpK ) {
				vars.IK[i] = tempiK;
			}
		}
	}
}



void INIT(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
{
	FastNa_init(paramsPtr, ionChannelsPtr);
	Nap_init(paramsPtr, ionChannelsPtr);
	Kslow_init(paramsPtr, ionChannelsPtr);
	NaKpump_init(paramsPtr, ionChannelsPtr);
}

void FX(allParameters* paramsPtr, allVariables* varsPtr)
{
	if (varsPtr->ionChannels.mirz.fastNa.isEnabled()) FastNa_fx(paramsPtr, varsPtr);
	if (varsPtr->ionChannels.mirz.persistentNa.isEnabled()) Nap_fx(paramsPtr, varsPtr);
	if (varsPtr->ionChannels.mirz.slowK.isEnabled()) Kslow_fx(paramsPtr, varsPtr);
	if (varsPtr->ionChannels.mirz.pump.isEnabled()) NaKpump_fx(paramsPtr, varsPtr);
}

std::vector<IIonChParams*> LS(IonChannels* ionChannels)
{
	auto all = std::vector<IIonChParams*>({
		&ionChannels->mirz.fastNa,
		&ionChannels->mirz.persistentNa,
		&ionChannels->mirz.slowK,
		&ionChannels->mirz.pump
	});

	std::erase_if(all, [](auto* ch) { return !ch->isEnabled(); });

	return all;
}

} // MIRZ