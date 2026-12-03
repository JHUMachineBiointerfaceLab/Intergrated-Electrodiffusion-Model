//
// Created by kopal on 7/21/2026.
//

#ifndef FIBERMODELING_CONFIGUTILS_H
#define FIBERMODELING_CONFIGUTILS_H

#include <expected>
#include <rfl.hpp>

#include "definitions.h"

namespace Config
{
    using EndPosition = rfl::Literal<"end">;
    using InjectionPosition = rfl::Variant<double, EndPosition>;

    using All = rfl::Literal<"all">;
    using Variables = rfl::Variant<All, std::vector<std::string>>;

    using NRName = rfl::Literal<"NR">;
    using Sparse = rfl::Literal<"Sparse">;
    using Compartments = rfl::Variant<All, NRName, Sparse, std::vector<int>>;

    // template<class... Ts>
    // struct overloads : Ts... { using Ts::operator()...; };
    template<class... Ts>
    struct overloaded : Ts... { using Ts::operator()...; };
    template<class... Ts> overloaded(Ts...) -> overloaded<Ts...>;

    /**
     * @param c "All", "NR", "Sparse" or a list of numbers
     * @param p
     * @return If "All" returns a list of all the compartment IDs
     * If "NR" returns a list of only the NR compartment IDs (params.fiber.NRidx)
     * If "Sparse", read the code
     * If a list of numbers, just the same list of numbers
     */
    [[nodiscard]]
    std::expected<std::vector<int>, std::error_code>
    ResolveCompartments(const Compartments& c, const allParameters& p);

    [[nodiscard]]
    double ResolvePosition(const InjectionPosition& position, const allParameters &p);

    [[nodiscard]]
    int ResolveCID(double x, const allParameters &p);

    [[nodiscard]]
    int SnapToNode(double, const allParameters &p);
}

#endif //FIBERMODELING_CONFIGUTILS_H
