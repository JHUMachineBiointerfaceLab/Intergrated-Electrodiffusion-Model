//
// Created by kopal on 6/29/2026.
//

#include "TIGER.h"

#include "definitions.h"

#include <math.h>

namespace TIGER
{
	/* NaV 1.7 */
	void Nav1x7_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
	{
		// & vars = ionChannelsPtr->mrg.fastNa;
		Nav1x7Params& vars = ionChannelsPtr->tiger.nav1x7;

		double am = 15.5 / (1 + exp((paramsPtr->fiber.Vr - 5) / (-12.08)));
		double bm = 35.2 / (1 + exp((paramsPtr->fiber.Vr + 72.7) / 16.7));
		double tempm = am / (am + bm);

		double ah = 0.38685 / (1 + exp((paramsPtr->fiber.Vr + 122.35) / 15.29));
		double bh = -0.00283 + 2.00283 / (1 + exp((paramsPtr->fiber.Vr + 5.5266) / (-12.70195)));
		double temph = ah / (ah + bh);

		double as = 0.00003 + 0.00092 / (1 + exp((paramsPtr->fiber.Vr + 93.9) / 16.6));
		double bs = 132.05 - 132.05 / (1 + exp((paramsPtr->fiber.Vr - 384.9) / 28.5));
		double temps = as / (as + bs);

		double tempg = vars.gbar * pow(tempm, 3) * temph * temps;

		vars.m.setConstant(paramsPtr->fiber.C, 0);
		vars.h.setConstant(paramsPtr->fiber.C, 0);
		vars.s.setConstant(paramsPtr->fiber.C, 0);
		vars.GNa.setConstant(paramsPtr->fiber.C, 0);
		vars.GK.setConstant(paramsPtr->fiber.C, 0);
		vars.INa.setConstant(paramsPtr->fiber.C, 0);
		vars.IK.setConstant(paramsPtr->fiber.C, 0);
		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				vars.m[i] = tempm;
				vars.h[i] = temph;
				vars.s[i] = temps;
				vars.GNa[i] = tempg;
			}
		}
	}

	void Nav1x7_fx(allParameters* paramsPtr, allVariables* varsPtr)
	{
		Nav1x7Params& vars = varsPtr->ionChannels.tiger.nav1x7;

		const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

		double am, bm, tm, minf;
		double ah, bh, th, hinf;
		double as, bs, ts, sinf;

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				double Q10 = paramsPtr->channels.Q10.Nav1x7;
				double V = VHalf[i];

				am = Q10 * 15.5 / (1 + exp((V - 5) / (-12.08)));
				bm = Q10 * 35.2 / (1 + exp((V + 72.7) / 16.7));
				tm = 1 / (am + bm);
				minf = am / (am + bm);
				vars.m[i] += (minf - vars.m[i]) * -expm1(-paramsPtr->t.dt / tm);

				ah = Q10 * 0.38685 / (1 + exp((V + 122.35) / 15.29));
				bh = Q10 * (-0.00283 + 2.00283 / (1 + exp((V + 5.5266) / (-12.70195))));
				th = 1 / (ah + bh);
				hinf = ah / (ah + bh);
				vars.h[i] += (hinf - vars.h[i]) * -expm1(-paramsPtr->t.dt / th);

				as = Q10 * (0.00003 + 0.00092 / (1 + exp((V + 93.9) / 16.6)));
				bs = Q10 * (132.05 - 132.05 / (1 + exp((V - 384.9) / 28.5)));
				ts = 1 / (as + bs);
				sinf = as / (as + bs);
				vars.s[i] += (sinf - vars.s[i]) * -expm1(-paramsPtr->t.dt / ts);

				vars.GNa[i] = vars.gbar * pow(vars.m[i], 3) * vars.h[i] * vars.s[i];
			}
			else
			{
				vars.GNa[i] = 0;
				vars.m[i] = 0;
				vars.h[i] = 0;
				vars.s[i] = 0;
			}
		}
	}

	/* NaV 1.8 */
	void Nav1x8_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
	{
		double tempm, temph, temps, tempu, tempg;

		Nav1x8Params& vars = ionChannelsPtr->tiger.nav1x8;

		double am = 2.85 - 2.839 / (1 + exp((paramsPtr->fiber.Vr - 1.159) / 13.95));
		double bm = 7.6205 / (1 + exp((paramsPtr->fiber.Vr + 46.463) / 8.8289));
		tempm = am / (am + bm);

		temph = 1 / (1 + exp((paramsPtr->fiber.Vr + 32.2) / 4));
		temps = 1 / (1 + exp((paramsPtr->fiber.Vr + 45) / 8));
		tempu = 1 / (1 + exp((paramsPtr->fiber.Vr + 51) / 8));

		tempg = vars.gbar * pow(tempm, 3) * temph * temps * tempu;

		vars.m.setConstant(paramsPtr->fiber.C, 0);
		vars.h.setConstant(paramsPtr->fiber.C, 0);
		vars.s.setConstant(paramsPtr->fiber.C, 0);
		vars.u.setConstant(paramsPtr->fiber.C, 0);
		vars.GNa.setConstant(paramsPtr->fiber.C, 0);
		vars.GK.setConstant(paramsPtr->fiber.C, 0);
		vars.INa.setConstant(paramsPtr->fiber.C, 0);
		vars.IK.setConstant(paramsPtr->fiber.C, 0);

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				vars.m[i] = tempm;
				vars.h[i] = temph;
				vars.s[i] = temps;
				vars.u[i] = tempu;
				vars.GNa[i] = tempg;
			}
		}
	}

	void Nav1x8_fx(allParameters* paramsPtr, allVariables* varsPtr)
	{
		Nav1x8Params& vars = varsPtr->ionChannels.tiger.nav1x8;

		const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

		double am, bm, tm, minf;
		double th, hinf;
		double as, bs, ts, sinf;
		double au, bu, tu, uinf;

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				double Q10 = paramsPtr->channels.Q10.Nav1x8;
				double V = VHalf[i];

				am = Q10 * (2.85 - 2.839 / (1 + exp((V - 1.159) / 13.95)));
				bm = Q10 * (7.6205 / (1 + exp((V + 46.463) / 8.8289)));
				tm = 1 / (am + bm);
				minf = am / (am + bm);
				vars.m[i] += (minf - vars.m[i]) * -expm1(-paramsPtr->t.dt / tm);

				th = (1 / Q10) * (1.218 + 42.043 * exp(-pow(V + 38.1, 2) / 461.4722));
				hinf = 1 / (1 + exp((V + 32.2) / 4));
				vars.h[i] += (hinf - vars.h[i]) * -expm1(-paramsPtr->t.dt / th);

				as = Q10 * (0.001 * 5.4203 / (1 + exp((V + 79.816) / 16.269)));
				bs = Q10 * (0.001 * 5.0757 / (1 + exp(-(V + 15.968) / 11.542)));
				ts = 1 / (as + bs);
				sinf = 1 / (1 + exp((V + 45) / 8));
				vars.s[i] += (sinf - vars.s[i]) * -expm1(-paramsPtr->t.dt / ts);

				au = Q10 * (0.0002 * 2.0434 / (1 + exp((V + 67.499) / 19.51)));
				bu = Q10 * (0.0002 * 1.9952 / (1 + exp(-(V + 30.963) / 14.792)));
				tu = 1 / (au + bu);
				uinf = 1 / (1 + exp((V + 51) / 8));
				vars.u[i] += (uinf - vars.u[i]) * -expm1(-paramsPtr->t.dt / tu);

				vars.GNa[i] = vars.gbar * pow(vars.m[i], 3) * vars.h[i] * vars.s[i] * vars.u[i];
			}
			else
			{
				vars.GNa[i] = 0;
				vars.m[i] = 0;
				vars.h[i] = 0;
				vars.s[i] = 0;
				vars.u[i] = 0;
			}
		}
	}

	/* NaV 1.9 */
	void Nav1x9_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
	{
		double tempm, temph, temps, tempi;

		Nav1x9Params& vars = ionChannelsPtr->tiger.nav1x9;

		double am = 1.032 / (1 + exp((paramsPtr->fiber.Vr + 6.99) / (-14.87115)));
		double bm = 5.79 / (1 + exp((paramsPtr->fiber.Vr + 130.4) / 22.9));
		tempm = am / (am + bm);

		double ah = 0.06435 / (1 + exp((paramsPtr->fiber.Vr + 73.26415) / 3.71928));
		double bh = 0.13496 / (1 + exp((paramsPtr->fiber.Vr + 10.27853) / (-9.09334)));
		temph = ah / (ah + bh);

		double as = 0.00000016 * exp(-paramsPtr->fiber.Vr / 12);
		double bs = 0.0005 / (1 + exp(-(paramsPtr->fiber.Vr + 32) / 23));
		temps = as / (as + bs);

		tempi = vars.gbar * tempm * temph * temps;

		vars.m.setConstant(paramsPtr->fiber.C, 0);
		vars.h.setConstant(paramsPtr->fiber.C, 0);
		vars.s.setConstant(paramsPtr->fiber.C, 0);
		vars.GNa.setConstant(paramsPtr->fiber.C, 0);
		vars.GK.setConstant(paramsPtr->fiber.C, 0);
		vars.INa.setConstant(paramsPtr->fiber.C, 0);
		vars.IK.setConstant(paramsPtr->fiber.C, 0);

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				vars.m[i] = tempm;
				vars.h[i] = temph;
				vars.s[i] = temps;
				vars.GNa[i] = tempi;
			}
		}
	}

	void Nav1x9_fx(allParameters* paramsPtr, allVariables* varsPtr)
	{
		double am, bm, tm, minf;
		double ah, bh, th, hinf;
		double as, bs, ts, sinf;

		Nav1x9Params& vars = varsPtr->ionChannels.tiger.nav1x9;

		const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				double Q10 = paramsPtr->channels.Q10.Nav1x9;
				double V = VHalf[i];

				am = Q10 * 1.032 / (1 + exp((V + 6.99) / (-14.87115)));
				bm = Q10 * 5.79 / (1 + exp((V + 130.4) / 22.9));
				tm = 1 / (am + bm);
				minf = am / (am + bm);
				vars.m[i] += (minf - vars.m[i]) * -expm1(-paramsPtr->t.dt / tm);

				ah = Q10 * 0.06435 / (1 + exp((V + 73.26415) / 3.71928));
				bh = Q10 * 0.13496 / (1 + exp((V + 10.27853) / (-9.09334)));
				th = 1 / (ah + bh);
				hinf = ah / (ah + bh);
				vars.h[i] += (hinf - vars.h[i]) * -expm1(-paramsPtr->t.dt / th);

				as = Q10 * 0.00000016 * exp(-V / 12.0);
				bs = Q10 * 0.0005 / (1 + exp(-(V + 32) / 23));
				ts = 1 / (as + bs);
				sinf = as / (as + bs);
				vars.s[i] += (sinf - vars.s[i]) * -expm1(-paramsPtr->t.dt / ts);

				vars.GNa[i] = vars.gbar * vars.m[i] * vars.h[i] * vars.s[i];
			}
			else
			{
				vars.GNa[i] = 0;
				vars.m[i] = 0;
				vars.h[i] = 0;
				vars.s[i] = 0;
			}
		}
	}

	/* Delayed Rectifier Potassium Channel */
	void Kdr_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
	{
		double tempn, tempg;

		KdrParams& vars = ionChannelsPtr->tiger.kdr;

		vars.n.setConstant(paramsPtr->fiber.C, 0);
		vars.GNa.setConstant(paramsPtr->fiber.C, 0);
		vars.GK.setConstant(paramsPtr->fiber.C, 0);
		vars.INa.setConstant(paramsPtr->fiber.C, 0);
		vars.IK.setConstant(paramsPtr->fiber.C, 0);

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				tempn = 1 / (1 + exp(-(paramsPtr->fiber.V0[i] + 25) / 15.4));
				tempg = vars.gbar * pow(tempn, 4);

				vars.GK[i] = tempg;
				vars.n[i] = tempn;
			}
		}
	};

	void Kdr_fx(allParameters* paramsPtr, allVariables* varsPtr)
	{
		double tn, ninf;

		KdrParams& vars = varsPtr->ionChannels.tiger.kdr;

		const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				double Q10 = paramsPtr->channels.Q10.Kdr;
				double V = VHalf[i];

				if (V < -31)
				{
					tn = 1000 * (0.000688 + 1 / (exp((V + 75.2) / 6.5) + exp((V - 131.5) / (-34.8))));
				}
				else
				{
					tn = (0.16 + 0.8 * exp(-0.0267 * (V + 11)));
				}
				tn *= 1 / Q10;

				ninf = 1 / (1 + exp(-(V + 25) / 15.4));

				vars.n[i] += (ninf - vars.n[i]) * -expm1(-paramsPtr->t.dt / tn);

				vars.GK[i] = vars.gbar * pow(vars.n[i], 4);
			}
			else
			{
				vars.GK[i] = 0;
				vars.n[i] = 0;
			}
		}
	};

	/* Non-inactivating M/KCNQ Potassium Channel */
	void KM_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
	{
		double tempn, tempg;

		KMParams& vars = ionChannelsPtr->tiger.km;

		tempn = 1 / (1 + exp(-(paramsPtr->fiber.Vr + 30) / 6));
		tempg = vars.gbar * tempn;

		vars.ns.setConstant(paramsPtr->fiber.C, 0);
		vars.nf.setConstant(paramsPtr->fiber.C, 0);
		vars.GNa.setConstant(paramsPtr->fiber.C, 0);
		vars.GK.setConstant(paramsPtr->fiber.C, 0);
		vars.INa.setConstant(paramsPtr->fiber.C, 0);
		vars.IK.setConstant(paramsPtr->fiber.C, 0);

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				vars.GK[i] = tempg;
				vars.ns[i] = tempn;
				vars.nf[i] = tempn;
			}
		}
	};

	void KM_fx(allParameters* paramsPtr, allVariables* varsPtr)
	{
		double ninf;
		double tns;
		double anf, bnf, tnf;

		KMParams& vars = varsPtr->ionChannels.tiger.km;

		const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				double Q10 = paramsPtr->channels.Q10.KM;
				double V = VHalf[i];

				ninf = 1 / (1 + exp(-(V + 30) / 6));

				if (V < -60)
				{
					tns = 219;
				}
				else
				{
					tns = (13 * V + 1000);
				}
				tns *= 1 / Q10;

				vars.ns[i] += (ninf - vars.ns[i]) * -expm1(-paramsPtr->t.dt / tns);

				anf = Q10 * 0.00395 * exp((V + 30) / 40);
				bnf = Q10 * 0.00395 * exp(-(V + 30) / 20);
				tnf = 1 / (anf + bnf);

				vars.nf[i] += (ninf - vars.nf[i]) * -expm1(-paramsPtr->t.dt / tnf);

				vars.GK[i] = vars.gbar * (vars.ns[i] / 4 + 3 *vars.nf[i] / 4);
			}
			else
			{
				vars.GK[i] = 0;
				vars.ns[i] = 0;
				vars.nf[i] = 0;
			}
		}
	};

	/* Fast-inactivating A-Type Potassium Channel */
	void KA_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
	{
		double tempnrt4, tempn, temph, tempg;

		KAParams& vars = ionChannelsPtr->tiger.ka;

		tempnrt4 = (1 / (1 + exp(-(paramsPtr->fiber.Vr + 5.4 - 15) / 16.4)));
		tempn = pow(tempnrt4, 4);
		temph = 1 / (1 + exp((paramsPtr->fiber.Vr + 49.9 - 15) / 4.6));
		tempg = vars.gbar * tempn * temph;

		vars.n.setConstant(paramsPtr->fiber.C, 0);
		vars.h.setConstant(paramsPtr->fiber.C, 0);
		vars.GNa.setConstant(paramsPtr->fiber.C, 0);
		vars.GK.setConstant(paramsPtr->fiber.C, 0);
		vars.INa.setConstant(paramsPtr->fiber.C, 0);
		vars.IK.setConstant(paramsPtr->fiber.C, 0);

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				vars.GK[i] = tempg;
				vars.n[i] = tempn;
				vars.h[i] = temph;
			}
		}
	};

	void KA_fx(allParameters* paramsPtr, allVariables* varsPtr)
	{
		double tn, ninfrt4, ninf;
		double th, hinf;

		KAParams& vars = varsPtr->ionChannels.tiger.ka;

		const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				double Q10 = paramsPtr->channels.Q10.KA;
				double V = VHalf[i];

				tn = (1 / Q10) * (0.25 + 10.04 * exp(-pow(V + 24.67, 2) / 2.4221e3));
				ninfrt4 = (1 / (1 + exp(-(V + 5.4 - 15) / 16.4)));
				ninf = pow(ninfrt4, 4);
				vars.n[i] += (ninf - vars.n[i]) * -expm1(-paramsPtr->t.dt / tn);

				th = 20 + 50 * exp(-pow(V + 40, 2) / 3200.0);
				if (th < 5) th = 5;
				th /= Q10;
				hinf = 1 / (1 + exp((V + 49.9 - 15) / 4.6));
				vars.h[i] += (hinf - vars.h[i]) * -expm1(-paramsPtr->t.dt / th);

				vars.GK[i] = vars.gbar * vars.n[i] * vars.h[i];
			}
			else
			{
				vars.GK[i] = 0;
				vars.n[i] = 0;
				vars.h[i] = 0;
			}
		}
	};

	/* Sodium-dependent Potassium Channel */
	void KNa_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
	{
		double tempw, tempg;

		KNaParams& vars = ionChannelsPtr->tiger.kna;

		tempw = 0.37 / (1 + pow(38.7 / paramsPtr->fiber.Nai0, 3.5));
		tempg = vars.gbar * tempw;


		vars.w.setConstant(paramsPtr->fiber.C, 0);
		vars.GNa.setConstant(paramsPtr->fiber.C, 0);
		vars.GK.setConstant(paramsPtr->fiber.C, 0);
		vars.INa.setConstant(paramsPtr->fiber.C, 0);
		vars.IK.setConstant(paramsPtr->fiber.C, 0);

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				vars.GK[i] = tempg;
				vars.w[i] = tempw;
			}
		}
	};

	void KNa_fx(allParameters* paramsPtr, allVariables* varsPtr)
	{
		KNaParams& vars = varsPtr->ionChannels.tiger.kna;

		const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				vars.w[i] = 0.37 / (1 + pow(38.7 / varsPtr->Nai[i], 3.5));
				vars.GK[i] = vars.gbar * vars.w[i];
			}
			else
			{
				vars.GK[i] = 0;
				vars.w[i] = 0;
			}
		}
	};

	/* HCN or h Channel */
	void HCN_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
	{
		double tempn, tempiNa, tempiK;

		HCNParams& vars = ionChannelsPtr->tiger.hcn;

		vars.ns.setConstant(paramsPtr->fiber.C, 0);
		vars.nf.setConstant(paramsPtr->fiber.C, 0);
		vars.GNa.setConstant(paramsPtr->fiber.C, 0);
		vars.GK.setConstant(paramsPtr->fiber.C, 0);
		vars.INa.setConstant(paramsPtr->fiber.C, 0);
		vars.IK.setConstant(paramsPtr->fiber.C, 0);

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				tempn = 1.0 / (1 + exp((paramsPtr->fiber.V0[i] + 87.2) / 9.7));

				tempiNa = (vars.gbar / 2) * (tempn);
				tempiK = (vars.gbar / 2) * (tempn);

				vars.GNa[i] = tempiNa;
				vars.GK[i] = tempiK;
				vars.ns[i] = tempn;
				vars.nf[i] = tempn;
			}
		}
	};

	void HCN_fx(allParameters* paramsPtr, allVariables* varsPtr)
	{
		double ninf;
		double tns;
		double tnf;

		HCNParams& vars = varsPtr->ionChannels.tiger.hcn;

		const Eigen::VectorXd VHalf = (varsPtr->V[1] + varsPtr->V[0]) / 2;

		for (int i = 0; i < paramsPtr->fiber.C; i++)
		{
			if (ENABLED())
			{
				double Q10 = paramsPtr->channels.Q10.HCN;
				double V = VHalf[i];

				ninf = 1.0 / (1 + exp((V + 87.2) / 9.7));

				if (V < -70)
				{
					tns = (2500 + 100 * exp((V + 240) / 50));
				}
				else
				{
					tns = (300 + 542 * exp((V + 25) / (-20)));
				}
				tns *= 1 / Q10;

				vars.ns[i] += (ninf - vars.ns[i]) * -expm1(-paramsPtr->t.dt / tns);

				if (V < -70)
				{
					tnf = 250 + 12 * exp((V + 240) / 50);
				}
				else
				{
					tnf = 140 + 50 * exp((V + 25) / (-20));
				}
				tnf *= 1 / Q10;

				vars.nf[i] += (ninf - vars.nf[i]) * -expm1(-paramsPtr->t.dt / tnf);

				vars.GNa[i] = (vars.gbar / 2) * ((vars.ns[i] + vars.nf[i]) / 2);
				vars.GK[i] = (vars.gbar / 2) * ((vars.ns[i] + vars.nf[i]) / 2);
			}
			else
			{
				vars.GNa[i] = 0;
				vars.GK[i] = 0;
				vars.ns[i] = 0;
				vars.nf[i] = 0;
			}
		}
	};

	void NaKpump_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
	{
		NaKPumpParams& vars = ionChannelsPtr->tiger.pump;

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
					vars.INa[i] = tempiNa + vars.extra_iNa;
				}
				if ( paramsPtr->opts.enablePumpK ) {
					vars.IK[i] = tempiK + vars.extra_iK;
				}
			}
		}
	};

	void NaKpump_fx(allParameters* paramsPtr, allVariables* varsPtr) {
		NaKPumpParams& vars = varsPtr->ionChannels.tiger.pump;

		vars.INa.setConstant(paramsPtr->fiber.C, 0);
		vars.IK.setConstant(paramsPtr->fiber.C, 0);

		for ( int i = 0; i < paramsPtr->fiber.C; i++ ) {
			if (ENABLED()) {

				double cubedenom = 1 / pow(varsPtr->Nai[i] + 8, 3);
				double tempiK = -vars.gbar / ((1 + 1 / varsPtr->Kp[i]) * (1 + 1 / varsPtr->Kp[i])) * (1.62 / (1 + 300.7630 * cubedenom) + 1 / (1 + 308915.776 * cubedenom));
				double tempiNa = -1.5 * tempiK;

				if ( paramsPtr->opts.enablePumpNa ) {
					vars.INa[i] = tempiNa + vars.extra_iNa;
				}
				if ( paramsPtr->opts.enablePumpK ) {
					vars.IK[i] = tempiK + vars.extra_iK;
				}
			}
		}
	}

    void INIT(allParameters* paramsPtr, IonChannels* ionChannelsPtr)
    {
		Nav1x7_init(paramsPtr, ionChannelsPtr);
    	Nav1x8_init(paramsPtr, ionChannelsPtr);
    	Nav1x9_init(paramsPtr, ionChannelsPtr);
    	Kdr_init(paramsPtr, ionChannelsPtr);
    	KM_init(paramsPtr, ionChannelsPtr);
    	KA_init(paramsPtr, ionChannelsPtr);
    	KNa_init(paramsPtr, ionChannelsPtr);
    	HCN_init(paramsPtr, ionChannelsPtr);
		NaKpump_init(paramsPtr, ionChannelsPtr);
    }

    void FX(allParameters* paramsPtr, allVariables* varsPtr)
    {
    	if (varsPtr->ionChannels.tiger.nav1x7.isEnabled()) Nav1x7_fx(paramsPtr, varsPtr);
    	if (varsPtr->ionChannels.tiger.nav1x8.isEnabled()) Nav1x8_fx(paramsPtr, varsPtr);
    	if (varsPtr->ionChannels.tiger.nav1x9.isEnabled()) Nav1x9_fx(paramsPtr, varsPtr);
    	if (varsPtr->ionChannels.tiger.kdr.isEnabled()) Kdr_fx(paramsPtr, varsPtr);
    	if (varsPtr->ionChannels.tiger.km.isEnabled()) KM_fx(paramsPtr, varsPtr);
    	if (varsPtr->ionChannels.tiger.ka.isEnabled()) KA_fx(paramsPtr, varsPtr);
    	if (varsPtr->ionChannels.tiger.kna.isEnabled()) KNa_fx(paramsPtr, varsPtr);
    	if (varsPtr->ionChannels.tiger.hcn.isEnabled()) HCN_fx(paramsPtr, varsPtr);
		if (varsPtr->ionChannels.tiger.pump.isEnabled()) NaKpump_fx(paramsPtr, varsPtr);
    }

    std::vector<IIonChParams*> LS(IonChannels* ionChannels)
    {
        auto all = std::vector<IIonChParams*>({
			&ionChannels->tiger.nav1x7,
        	&ionChannels->tiger.nav1x8,
        	&ionChannels->tiger.nav1x9,
        	&ionChannels->tiger.kdr,
        	&ionChannels->tiger.km,
        	&ionChannels->tiger.ka,
        	&ionChannels->tiger.kna,
        	&ionChannels->tiger.hcn,
        	&ionChannels->tiger.pump,
        });

    	std::erase_if(all, [](auto* ch) { return !ch->isEnabled(); });

    	return all;
    }
}