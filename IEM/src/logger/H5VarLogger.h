#pragma once

#include <H5Cpp.h>

#include "ILogger.h"
#include "H5DatasetLogger.h"
#include "Introspection.h"
#include "Policies.h"

#include <rfl.hpp>

#include "ConfigUtils.h"

namespace Config
{

	struct LoggerConfig
	{
		double buffer_duration;
		double period;
		Variables vars;
		Compartments compartments;

		std::vector<PolicyConfig> policies;
	};
}

class H5VarLogger;

namespace Runtime
{
	[[nodiscard]]
	std::expected<std::unique_ptr<H5VarLogger>, std::error_code>
	MakeLogger(const Config::LoggerConfig& config, const allParameters& params, const std::filesystem::path& path);
}

class H5VarLogger : public ILogger
{

public:
	H5VarLogger(double period_ms, std::vector<std::string>& vars_to_watch, std::vector<int>& compartments, uint16_t buffer_depth_cnt, std::filesystem::path filepath);
	~H5VarLogger();
	void close() override;

	void logAllVars(double time, allParameters& params, allVariables &vars) override;

	std::vector<int> compartments() { return compartments_; }

	static const std::vector<std::string> ScalarNames;

	// Let the factory method emplace the policies we own
	friend std::expected<std::unique_ptr<H5VarLogger>, std::error_code>
	Runtime::MakeLogger(const Config::LoggerConfig& config, const allParameters& params, const std::filesystem::path& path);

private:
	hid_t fapl_;
	herr_t fapl_stat_;

	std::filesystem::path logdir_;
	std::list<H5::H5File> files_;
	unsigned int previousSecond = 0;

	H5DatasetLogger<double> timeLogger;
	std::unordered_map<std::string, H5DatasetLogger<double>> scalar_loggers_;
	std::vector<int> compartments_;

	class Dataset {
	public:
		Dataset(H5DatasetLogger<double>* log, Retriever* retriever) : log_(log), retriever_(retriever) {};

		H5DatasetLogger<double> *log_;
		Retriever* retriever_;

		auto get(const allVariables& vars) { return retriever_->get(vars, retriever_->accessor); }
	};

	std::vector<Dataset*> datasets;
};
