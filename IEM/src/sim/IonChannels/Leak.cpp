//
// Created by kopal on 6/18/2026.
//

#include "Leak.h"

#include "definitions.h"

std::tuple<double, double, double, double> calculate_leak_g(allParameters* paramsPtr, IonChannels* ionChannelsPtr) {

	IonChannels* chs = ionChannelsPtr;
	int idx = paramsPtr->fiber.C / 2;

	double gLNa = 0, gLK = 0, extra_iNa = 0, extra_iK = 0;

	if (paramsPtr->fiber.fiberType != "C") throw std::runtime_error("Must be a C Fiber to calculate leak!");

	double GmNa = 0;
	double GmK = 0;
	double ImNa = 0;
	double ImK = 0;
	for (const auto ch : TIGER::LS(chs))
	{
		GmNa += ch->GNa[idx];
		GmK += ch->GK[idx];
		ImNa += ch->INa[idx];
		ImK += ch->IK[idx];
	}

	ImNa += GmNa * (paramsPtr->fiber.V0[idx] - paramsPtr->fiber.EmNa0);
	ImK += GmK * (paramsPtr->fiber.V0[idx] - paramsPtr->fiber.EmK0);

	if (paramsPtr->opts.enableNaL) {
		gLNa = -ImNa / (paramsPtr->fiber.Vr - paramsPtr->fiber.EmNa0);
		if (gLNa < 0)
		{
			extra_iNa = -ImNa;
			gLNa = 0;
		}
	}

	if (paramsPtr->opts.enableKL) {
		gLK = -ImK / (paramsPtr->fiber.Vr - paramsPtr->fiber.EmK0);
		if (gLK < 0)
		{
			extra_iK = -ImK;
			gLK = 0;
		}
	}

	return { gLNa, gLK, extra_iNa, extra_iK };
};

void leak_init(allParameters* paramsPtr, IonChannels* ionChannelsPtr) {
	LeakParams& vars = ionChannelsPtr->leak.leak;

	vars.GNa.setConstant(paramsPtr->fiber.C, 0);
	vars.GK.setConstant(paramsPtr->fiber.C, 0);
	vars.INa.setConstant(paramsPtr->fiber.C, 0);
	vars.IK.setConstant(paramsPtr->fiber.C, 0);

	for (size_t i = 0; i < paramsPtr->fiber.C; i++)
	{
		if (ENABLED())
		{
			int pat = paramsPtr->fiber.axonpat[i];
			vars.GNa[i] = vars.gL_Na[pat];
			vars.GK[i] = vars.gL_K[pat];
		}
	}
};

void leak_fx(allParameters* paramsPtr, allVariables* varsPtr) {
	// Pass - GNa and GK don't change at runtime
};