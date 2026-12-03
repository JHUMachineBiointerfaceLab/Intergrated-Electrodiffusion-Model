//
// Created by kopal on 6/18/2026.
//

#ifndef FIBERMODELING_UTILS_H
#define FIBERMODELING_UTILS_H

#include <array>
#include <vector>
#include <eigen3/Eigen/Core>

#define CHEN(name, i)	paramsPtr->channels.FiberChannelIncl.name[paramsPtr->fiber.axonpat[i]]
#define ENABLED()	(vars.enabled[paramsPtr->fiber.axonpat[i]])

/**
Approximates the function
          x
   ----------------
     1 - exp(x*a)

which has a hole at x=0
*/
double vtrap(double x, double alpha);

struct IIonChParams
{
    double gbar;
    std::array<bool, 4> enabled{ false, false, false, false };
    Eigen::VectorXd GK;
    Eigen::VectorXd GNa;

    // Some channels (pumps) operate as a current source and are not defined by a conductance
    Eigen::VectorXd INa;
    Eigen::VectorXd IK;

    bool isEnabled()
    {
        return enabled[0] || enabled[1] || enabled[2] || enabled[3];
    }
};


#endif //FIBERMODELING_UTILS_H
