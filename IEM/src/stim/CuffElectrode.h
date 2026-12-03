//
// Created by kopal on 6/5/2026.
//

#ifndef FIBERMODELING_CUFFELECTRODE_H
#define FIBERMODELING_CUFFELECTRODE_H

#include <IStimElectrode.h>
#include "ConfigUtils.h"

#include <rfl.hpp>

namespace Config
{
    struct CuffElectrodeConfig
    {
        using Tag = rfl::Literal<"cuff">;
        InjectionPosition start;
        InjectionPosition stop;
    };
}

class CuffElectrode : public IStimElectrode
{
private:
    double start_, stop_;

public:
    CuffElectrode(double start, double stop) : start_(start), stop_(stop) {};
    ~CuffElectrode() override {};

    std::vector<double> resistance(const allParameters& p) override
    {
        std::vector<double> res = std::vector<double>(p.fiber.C, 0);

        for (int i = 0; i < p.fiber.C; i++)
        {
            // double x = p.fiber.xC[i];
            if (i >= start_ && i <= stop_)
            {
                res[i] = 1;
            }
        }

        return res;
    };
};

namespace Runtime
{
    [[nodiscard]]
    std::expected<CuffElectrode, std::error_code>
    inline MakeCuffElectrode(const Config::CuffElectrodeConfig& config, const allParameters& p)
    {
        auto exp_start = Config::ResolvePosition(config.start, p);
        auto exp_stop = Config::ResolvePosition(config.stop, p);

        return CuffElectrode(exp_start, exp_stop);
    }
}

#endif //FIBERMODELING_CUFFELECTRODE_H
