//
// Created by kopal on 6/2/2026.
//

/**
 * An interface that defines a generic logger policy
 * These are used to conditionally enable/disable logging at
 * runtime based on many different types of events, such as
 *   - A pre-defined timer
 *   - When a variable changes/passes a threshold
 *       - For example, when the membrane potential exceeds
 *         a value, indicating a possible AP
 * The interface is solely responsible for determining if the
 * current line should be logged or not. The actually logging
 * mechanism will be implemented by the ILogger implementation
 * 1) The ILogger instance will receive the latest state via
 *    its `push` method
 * 2) The ILogger will downsample (decimate) to a slower rate
 * 3) The ILogger will push the state onto its buffer
 * 4) The ILogger will push the state to the policies
 * 5) The ILogger will check if the policies are "active"
 *    - If any are active, the ILogger immediately dumps its
 *      buffer to disk and records the current state
 */

#ifndef FIBERMODELING_ILOGGERPOLICY_H
#define FIBERMODELING_ILOGGERPOLICY_H

#include "definitions.h"


class ILoggerPolicy
{
public:
    virtual ~ILoggerPolicy() = default;

    virtual void push(double time, allVariables &vars) = 0;
    virtual bool active() = 0;

    virtual bool dumpBuffer()
    {
        return true;
    }
};

#endif //FIBERMODELING_ILOGGERPOLICY_H
