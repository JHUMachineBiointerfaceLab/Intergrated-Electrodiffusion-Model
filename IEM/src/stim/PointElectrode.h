//
// Created by kopal on 6/5/2026.
//

#ifndef FIBERMODELING_POINTELECTRODE_H
#define FIBERMODELING_POINTELECTRODE_H

#include <vector>
#include <memory>
#include <expected>

#include "definitions.h"
#include "IStimElectrode.h"
#include "ConfigUtils.h"

namespace Config
{
    struct PointElectrodeConfig
    {
        using Tag = rfl::Literal<"point">;
        double x;
        double z;
    };
}

class PointElectrode : public IStimElectrode
{

private:
    double x_ = 0;  /// cm, Lateral position along the axon
    double z_ = 0;  /// cm, Distance above the axon (from the boundary membrane)

public:

    PointElectrode(double x, double z) : x_(x), z_(z) {};
    ~PointElectrode() override {};

    /**
     * R = rho_e / (4 * PI * r)
     * Ve = I_stim * R
     * Returns `R`
     *
     * @param p Configuration and geometry of the axon
     * @return The resistance from each compartment to the electrode in kOhms
     */
    std::vector<double> resistance(const allParameters& p) override
    {
        std::vector<double> res = std::vector<double>(p.fiber.C, 0);

        for (int i = 0; i < p.fiber.C; i++)
        {
            double x = fabs(p.fiber.xC[i] - this->x_);           // cm
            double r = sqrt(x*x + z_*z_);                        // cm
            res[i] = p.constants.rhoe / (4 * p.constants.PI * r);   // (kOhm * cm) / cm = kOhm
        }

        return res;
    };
};

namespace Runtime
{
    [[nodiscard]]
    std::expected<PointElectrode, std::error_code>
    inline MakePointElectrode(const Config::PointElectrodeConfig& config, const allParameters &p)
    {
        double x = Config::ResolvePosition(config.x, p);
        return PointElectrode(x, config.z);
    }
}

#endif //FIBERMODELING_POINTELECTRODE_H
