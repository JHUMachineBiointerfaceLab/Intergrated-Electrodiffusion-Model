//
// Created by kopal on 6/18/2026.
//

#include <math.h>
#include <cmath>

#include "Utils.h"

double vtrap(double x, double alpha)
{
    if ( abs(x * alpha) > 1e-6 )
    {
        return x / (-std::expm1(x * alpha));
    }
    else
    {
        double ret = alpha
                        + (x * pow(alpha, 2)) / 2
                        + (pow(x, 2) * pow(alpha, 3)) / 6;
        return -1 / ret;
    }
}