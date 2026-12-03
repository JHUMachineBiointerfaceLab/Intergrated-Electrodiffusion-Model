#pragma once

#include <boost/circular_buffer.hpp>
#include <spdlog/spdlog.h>

#include "definitions.h"
#include "ILoggerPolicy.h"

class ILogger
{

	struct TimedVars
	{
		double time = 0.0;
		allVariables vars;
	};

	std::vector<ILoggerPolicy*> policies;
	boost::circular_buffer<TimedVars> buffer;

protected:
	double log_period_ms = -1;
	double last_log_time_ms = -std::numeric_limits<double>::infinity();
	bool last_push_is_active = false;	/// Determines when the policies change - (in)active

	std::vector<std::unique_ptr<ILoggerPolicy>> owned_policies_;

public:
	virtual ~ILogger() {};

	ILogger(double _log_period_ms, uint16_t buffer_size_cnt) : buffer(buffer_size_cnt), log_period_ms(_log_period_ms)
	{
		spdlog::info("[ILogger] - Buffer size: {}", buffer_size_cnt);
	}

	void flush(allParameters& params)
	{
		for (auto& [time, vars] : buffer)
		{
			this->logAllVars(time, params, vars);
		}
		buffer.clear();
	}

	virtual void close() = 0;

	/**
	 * 1) If a policy just started
	 *    a) Flush the buffer and current point
	 *    b) Align the downsampling period with this moment
	 *    c) return
	 * 2) Downsample
	 * 3) Determine if the current sample should be saved
	 *    a) A policy is active
	 * 4) Else, save in buffer
	 */
	void push(double time, allParameters& params, allVariables &vars)
	{
		bool any_policies_active = false;
		for (auto policy : policies)
		{
			policy->push(time, vars);
			any_policies_active |= policy->active();
		}

		// 1) If a policy just started
		bool policy_change = last_push_is_active != any_policies_active;
		if (policy_change && any_policies_active)
		{
			// A) flush the buffer to disk
			// spdlog::info("[ILogger] - Logging policy started! Flushing buffer - " << buffer.size());
			this->flush(params);

			// B) Save the current sample
			this->logAllVars(time, params, vars);

			// C) Return
			last_log_time_ms = time;
			last_push_is_active = true;
			return;
		}
		else if (policy_change && !any_policies_active)
		{
			last_push_is_active = false;
			// continue
		}

		// 2) Downsample
		// TODO: Make this numerically stable
		// Checking equality of doubles is not recommended
		bool period_timeout = time >= (last_log_time_ms + log_period_ms);
		if (!period_timeout) return;
		last_log_time_ms = time;

		// 3) Save if a policy is active
		if (any_policies_active)
		{
			this->logAllVars(time, params, vars);
		}
		// 4) Else, push to buffer
		else
		{
			TimedVars timed_vars = { time, vars };
			this->buffer.push_back(std::move(timed_vars));
		}
	}

	virtual void logAllVars(double time, allParameters& params, allVariables &vars) = 0;

	void registerPolicy(ILoggerPolicy *policy)
	{
		policies.push_back(policy);
	}
};

