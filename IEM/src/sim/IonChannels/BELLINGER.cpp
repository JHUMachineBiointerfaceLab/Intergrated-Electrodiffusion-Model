//
// Created by kopal on 6/18/2026.
//

#include "BELLINGER.h"

#include "definitions.h"

namespace BELLINGER
{

void FastNa_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr) {

	double tempm, temph, tempg;

	FastNaParams& vars = ionChannelsPtr->bell.fastNa;

	vars.m.setConstant(paramsPtr->fiber.C, 0);
	vars.h.setConstant(paramsPtr->fiber.C, 0);
	vars.GNa.setConstant(paramsPtr->fiber.C, 0);
	vars.GK.setConstant(paramsPtr->fiber.C, 0);
	vars.INa.setConstant(paramsPtr->fiber.C, 0);
	vars.IK.setConstant(paramsPtr->fiber.C, 0);

	for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
		if (ENABLED()) {
			double V = paramsPtr->fiber.V0[ i ];

			double am = 6.57 * vtrap(V + 11.4, -1.0 / 10.3);
			double bm = -0.304 * vtrap(V + 15.7, 1.0 / 9.16);
			tempm = am / (am + bm);

			double ah = -0.34 * vtrap(V + 104.0, 1.0 / 11.0);
			double bh = 12.6 / (1 + exp(-(V + 21.8) / 13.4));
			temph = ah / (ah + bh);

			tempg = vars.gbar * pow(tempm, 3) * temph;

			vars.m[ i ] = tempm;
			vars.h[ i ] = temph;
			vars.GNa[ i ] = tempg;
		}
	}

}

void FastNa_fx(allParameters* paramsPtr, allVariables* varsPtr) {

	double am, bm, tm, minf;
	double ah, bh, th, hinf;

	FastNaParams& vars = varsPtr->ionChannels.bell.fastNa;

	const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

	for (int i = 0; i < paramsPtr->fiber.C; i++) {

		double V = VHalf[i];

		if (ENABLED()) {

			double mQ10 = paramsPtr->channels.Q10.Nav1x6m;
			double hQ10 = paramsPtr->channels.Q10.Nav1x6h;

			am = 6.57 * vtrap(V + 11.4, -1.0 / 10.3);
			bm = -0.304 * vtrap(V + 15.7, 1.0 / 9.16);
			tm = 1 / (mQ10 * (am + bm));
			minf = am / (am + bm);
			vars.m[i] += (minf - vars.m[i]) * -expm1(-paramsPtr->t.dt / tm);

			ah = -0.34 * vtrap(V + 104.0, 1.0 / 11.0);
			bh = 12.6 / (1 + exp(-(V + 21.8) / 13.4));
			th = 1 / (hQ10*(ah + bh));
			hinf = ah / (ah + bh);
			vars.h[i] += (hinf - vars.h[i]) * -expm1(-paramsPtr->t.dt / th);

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
	PersistentNaParams& vars = ionChannelsPtr->bell.persistentNa;

	double V = paramsPtr->fiber.Vr;

	double am = 0.0353 * vtrap(V + 17.0, -1.0 / 10.2);
	double bm = -0.000883 * vtrap(V + 24.0, 1.0 / 10.0);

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
	PersistentNaParams& vars = varsPtr->ionChannels.bell.persistentNa;

	const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

	for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {

		if (ENABLED()) {

			double V = VHalf[i];

			double Q10 = paramsPtr->channels.Q10.Nap;

			double ap = 0.0353 * vtrap(V + 17.0, -1.0 / 10.2);
			double bp = -0.000883 * vtrap(V + 24.0, 1.0 / 10.0);

			double p_tau = 1 / (Q10*(ap + bp));
			double p_inf = ap / (ap + bp);
			vars.p[i] += (p_inf - vars.p[i]) * -expm1(-paramsPtr->t.dt / p_tau);

			vars.GNa[i] = vars.gbar * pow(vars.p[i], 3);
		}
		else {
			vars.GNa[ i ] = 0;
			vars.p[ i ] = 0;
		}
	}
}

void Kslow_init(allParameters* paramsPtr, IonChannels* ionChannels) {

	SlowKParams& vars = ionChannels->bell.slowK;

	double V = paramsPtr->fiber.Vr;

	double a = 0.3 / (1 + exp(-(V + 43.0)/5.0));
	double b = 0.03 / (1 + exp(-(V + 80.0)));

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

	SlowKParams& vars = varsPtr->ionChannels.bell.slowK;

	const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

	for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {

		if (ENABLED()) {

			double V = fmax(-80, VHalf[i]);

			double a = 0.3 / (1 + exp(-(V + 43.0)/5.0));
			double b = 0.03 / (1 + exp(-(V + 80.0)));

			double Q10 = paramsPtr->channels.Q10.Kslow;

			double s_inf = a / (a + b);
			double s_tau = 1 / (Q10*(a + b));
			vars.s[i] += (s_inf - vars.s[i]) * -expm1(-paramsPtr->t.dt / s_tau);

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
	FastKParams& vars = ionChannelsPtr->bell.fastK;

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
	FastKParams& vars = varsPtr->ionChannels.bell.fastK;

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
			vars.n[i] += (n_inf - vars.n[i]) * -expm1(-paramsPtr->t.dt / n_tau);

			double gK = vars.gbar * pow(vars.n[i], 4);
			vars.GK[i] = gK;
		}
		else
		{
			vars.GK[i] = 0;
			vars.n[i] = 0;
		}
	}
}



void NaKPump_init(allParameters* paramsPtr, IonChannels* ionChannels)
{
	NaKPumpParams& vars = ionChannels->bell.pump;

	vars.GNa.setConstant(paramsPtr->fiber.C, 0);
	vars.GK.setConstant(paramsPtr->fiber.C, 0);
	vars.INa.setConstant(paramsPtr->fiber.C, 0);
	vars.IK.setConstant(paramsPtr->fiber.C, 0);

	const double INaKmax = vars.gbar;
	const double Kmnai = 27.9;
	const double Kmko = 5.3;

	double V = paramsPtr->fiber.Vr;
	double Q10 = paramsPtr->channels.Q10.pump;

	double fnk = (V + 150)/(V + 200);

	double ink = Q10*INaKmax*fnk/((1 + pow(Kmnai/paramsPtr->fiber.Nai0, 1.5))*(1 + Kmko/paramsPtr->fiber.Kp0));
	double ina = 3*ink;
	double ik = -2*ink;

	for (int i = 0; i < paramsPtr->fiber.C; i++)
	{
		if (ENABLED())
		{
			vars.IK[i] = ik;
			vars.INa[i] = ina;
		}
	}

}

void NaKPump_fx(allParameters* paramsPtr, allVariables * varsPtr)
{

	NaKPumpParams& vars = varsPtr->ionChannels.bell.pump;

	vars.GNa.setConstant(paramsPtr->fiber.C, 0);
	vars.GK.setConstant(paramsPtr->fiber.C, 0);
	vars.INa.setConstant(paramsPtr->fiber.C, 0);
	vars.IK.setConstant(paramsPtr->fiber.C, 0);

	const double INaKmax = vars.gbar;
	const double Kmnai = 27.9;
	const double Kmko = 5.3;

	const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

	double Q10 = paramsPtr->channels.Q10.pump;

	for (int i = 0; i < paramsPtr->fiber.C; i++)
	{
		if (ENABLED())
		{
			double V = fmax(-140, VHalf[i]);

			double fnk = (V + 150)/(V + 200);

			double ink = Q10*INaKmax*fnk/((1 + pow(Kmnai/varsPtr->Nai[i], 1.5))*(1 + Kmko/varsPtr->Kp[i]));
			double ina = 3*ink;
			double ik = -2*ink;

			vars.IK[i] = ik;
			vars.INa[i] = ina;
		}
	}
}


void INIT(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
{
	FastNa_init(paramsPtr, ionChannelsPtr);
	Nap_init(paramsPtr, ionChannelsPtr);
	Kslow_init(paramsPtr, ionChannelsPtr);
	KFast_init(paramsPtr, ionChannelsPtr);
	NaKPump_init(paramsPtr, ionChannelsPtr);
}

void FX(allParameters* paramsPtr, allVariables* varsPtr)
{
	if (varsPtr->ionChannels.bell.fastNa.isEnabled()) FastNa_fx(paramsPtr, varsPtr);
	if (varsPtr->ionChannels.bell.persistentNa.isEnabled()) Nap_fx(paramsPtr, varsPtr);
	if (varsPtr->ionChannels.bell.slowK.isEnabled()) Kslow_fx(paramsPtr, varsPtr);
	if (varsPtr->ionChannels.bell.fastK.isEnabled()) KFast_fx(paramsPtr, varsPtr);
	if (varsPtr->ionChannels.bell.pump.isEnabled()) NaKPump_fx(paramsPtr, varsPtr);
}

std::vector<IIonChParams*> LS(IonChannels* ionChannels)
{
	auto all = std::vector<IIonChParams*>({
		&ionChannels->bell.fastNa,
		&ionChannels->bell.persistentNa,
		&ionChannels->bell.slowK,
		&ionChannels->bell.fastK,
		&ionChannels->bell.pump,
	});

	std::erase_if(all, [](auto* ch) { return !ch->isEnabled(); });

	return all;
}

} // MRG02