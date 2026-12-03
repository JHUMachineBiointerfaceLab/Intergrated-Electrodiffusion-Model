//
// Created by kopal on 7/22/2026.
//

#include "ConfigUtils.h"

namespace Config
{

    std::expected<std::vector<int>, std::error_code>
    ResolveCompartments(const Compartments& c, const allParameters& p)
    {
        std::vector<int> compartments(0);
        const auto comps_visitor = overloaded
        {
            [&compartments, p](Config::All)
            {
                compartments.assign(p.fiber.C, 0);
                std::iota(compartments.begin(), compartments.end(), 0);
            },
            [&compartments, p](Config::NRName) { compartments = p.fiber.NRidx; },
            [&compartments, p](Config::Sparse)
            {
                if (p.fiber.fiberType == "A")
                {
                    // Get every NR, and the middle of every IN, JP, and PN
                    std::vector<int> templ(7);
                    templ[0] = static_cast<int>(ceil(p.fiber.c[IN] / 3.0));
                    templ[1] = p.fiber.c[IN] + static_cast<int>(ceil(p.fiber.c[JP] / 2.0));
                    templ[2] = (p.fiber.c[IN] + p.fiber.c[JP]) + static_cast<int>(ceil(p.fiber.c[PN] / 2.0));
                    templ[3] = p.fiber.c[IN] + p.fiber.c[JP] + p.fiber.c[PN];
                    for (int i = 0; i < 3; i++)
                    {
                        templ[4 + i] = p.fiber.cn - templ[2-i];
                    }

                    compartments.assign(templ.size() * p.fiber.N, 0);

                    for (int i = 0; i < p.fiber.N; i++)
                    {
                        int c_off = templ.size() * i;
                        int f_off = p.fiber.cn * i;
                        for (int j = 0; j < templ.size(); j++)
                        {
                            compartments[c_off + j] = f_off + templ[j];
                        }
                    }

                    int exp_pat[] = { IN, JP, PN, NR, PN, JP, IN };
                    for (int i = 0; i < compartments.size(); i++)
                    {
                        auto pat = p.fiber.axonpat[compartments[i]];
                        if (pat != exp_pat[i % templ.size()])
                            throw std::runtime_error("Error creating sparse compartment mask!");
                    }
                }
                else if (p.fiber.fiberType == "C")
                {
                    // Only track every 20th compartment
                    constexpr int offset = 20;
                    compartments.push_back(0);
                    while (compartments.back() + offset < p.fiber.C)
                    {
                        compartments.push_back(compartments.back() + offset);
                    }
                }
            },
            [&compartments, p](const std::vector<int>& cids)
            {
                compartments = cids;
            }
        };
        rfl::visit(comps_visitor, c);

        return compartments;
    }

    double ResolvePosition(const InjectionPosition& position, const allParameters &p)
    {
        double x;
        const auto visitor = overloaded
        {
            [&x](const double x_) { x = x_; },
            [p, &x](EndPosition) { x = p.fiber.xC[p.fiber.C - 1]; },
        };
        rfl::visit(visitor, position);
        return x;
    }

    int ResolveCID(double x, const allParameters &p)
    {
        double min_distance = std::numeric_limits<double>::infinity();
        std::optional<long> min_idx = std::nullopt;

        for (uint64_t idx = 0; idx < p.fiber.xC.size(); idx++)
        {
            double distance = fabs(p.fiber.xC[idx] - x);
            if (distance < min_distance)
            {
                min_distance = distance;
                min_idx = idx;
            }
        }

        assert(min_idx != std::nullopt);
        return min_idx.value();
    }

    int SnapToNode(double x, const allParameters &p)
    {
        if (p.fiber.fiberType == "C") return ResolveCID(x, p);

        double min_distance = std::numeric_limits<double>::infinity();
        std::optional<long> min_idx = std::nullopt;

        auto c_ids = p.fiber.NRidx;

        for (uint64_t idx = 0; idx < c_ids.size(); idx++)
        {
            double distance = fabs(p.fiber.xC[c_ids[idx]] - x);
            if (distance < min_distance)
            {
                min_distance = distance;
                min_idx = c_ids[idx];
            }
        }

        assert(min_idx != std::nullopt);
        return min_idx.value();
    }
}
