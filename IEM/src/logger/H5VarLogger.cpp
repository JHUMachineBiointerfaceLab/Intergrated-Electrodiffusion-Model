#include "H5VarLogger.h"

#include <fmt/format.h>
#include <utility>

#include "ConfigUtils.h"

using namespace H5;
namespace fs = std::filesystem;

const std::vector<std::string> H5VarLogger::ScalarNames {
	"Iinj",
	"CbNa",  "CbK",
	"ImNa_Net",  "ImK_Net",
	"IbNa_Net",  "IbK_Net",
	"Na_Net",  "K_Net"
};

H5VarLogger::H5VarLogger(double period_ms, std::vector<std::string>& vars_to_watch, std::vector<int>& compartments, uint16_t buffer_depth_cnt, fs::path logdir)
	: ILogger(period_ms, buffer_depth_cnt),
	  fapl_(H5Pcreate(H5P_FILE_ACCESS)), fapl_stat_(H5Pset_libver_bounds(fapl_, H5F_LIBVER_LATEST, H5F_LIBVER_LATEST)),
	  logdir_(std::move(logdir)),
      files_(1, std::move(H5File((logdir_ / "00.h5").string(), H5F_ACC_RDWR | H5F_ACC_CREAT, FileAccPropList(fapl_)))),
	  timeLogger(&files_.back(), "t", {}),
	  compartments_(compartments)	
{
	auto nC = compartments_.size();

	H5DatasetLogger<int> comp(&files_.back(), "compartments", { nC });
	comp.append(compartments_);

	for (const auto& var : vars_to_watch)
	{
		if (Introspection::varmap.contains(var))
		{
			datasets.push_back(new Dataset(new H5DatasetLogger<double>(&files_.back(), var, { nC }), &Introspection::varmap.at(var)));
		}
		else if (std::ranges::find(ScalarNames, var) != ScalarNames.end()) {
			scalar_loggers_.emplace(var, std::move(H5DatasetLogger<double>(&files_.back(), var, {})));
		}
		else
		{
			throw std::runtime_error("Unknown variable: " + var);
		}
	}

	H5Fstart_swmr_write(files_.back().getId());
}

H5VarLogger::~H5VarLogger() {
	close();
}

void H5VarLogger::close() {
	timeLogger.close();
	for (auto dataset : datasets) {
		dataset->log_->close();
	}
	for (auto& scalar : scalar_loggers_ | std::views::values) {
		scalar.close();
	}

	// files_.back().flush(H5F_SCOPE_LOCAL);
	files_.back().close();
}

void H5VarLogger::logAllVars(double time, allParameters& params, allVariables &vars)
{

	unsigned int secondNumber = static_cast<unsigned int>(floor(time / 1000.0));
	if (secondNumber != this->previousSecond)
	{
		this->previousSecond = secondNumber;
		auto& old_file = this->files_.back();

		auto new_name = this->logdir_ / fmt::format("{:02}.h5", secondNumber);
		auto new_path = new_name.string();
		spdlog::info("[H5VarLogger] - Opening new file: {}", new_path);
		auto& new_file = this->files_.emplace_back(new_path, H5F_ACC_RDWR | H5F_ACC_CREAT, FileAccPropList(fapl_));

		timeLogger.changeFile(&new_file);
		for (auto& scalar : scalar_loggers_ | std::views::values) {
			scalar.changeFile(&new_file);
		}

		for (auto d : this->datasets)
		{
			d->log_->changeFile(&new_file);
		}
		H5Fstart_swmr_write(files_.back().getId());

		old_file.flush(H5F_SCOPE_LOCAL);
		old_file.close();
	}

	std::vector<double> arg({ time });
	timeLogger.append(arg);
	if (scalar_loggers_.contains("Iinj"))		{ arg[0] = vars.Iinj[1];	scalar_loggers_.at("Iinj").append(arg); }
	if (scalar_loggers_.contains("CbNa"))		{ arg[0] = vars.CbNa;		scalar_loggers_.at("CbNa").append(arg); }
	if (scalar_loggers_.contains("CbK"))		{ arg[0] = vars.CbK;		scalar_loggers_.at("CbK").append(arg); }
	if (scalar_loggers_.contains("ImNa_Net"))	{ arg[0] = vars.ImNa_Net;	scalar_loggers_.at("ImNa_Net").append(arg); }
	if (scalar_loggers_.contains("ImK_Net"))	{ arg[0] = vars.ImK_Net;	scalar_loggers_.at("ImK_Net").append(arg); }
	if (scalar_loggers_.contains("IbNa_Net"))	{ arg[0] = vars.IbNa_Net;	scalar_loggers_.at("IbNa_Net").append(arg); }
	if (scalar_loggers_.contains("IbK_Net"))	{ arg[0] = vars.IbK_Net;	scalar_loggers_.at("IbK_Net").append(arg); }
	if (scalar_loggers_.contains("Na_Net"))	{ arg[0] = vars.Na_Net;		scalar_loggers_.at("Na_Net").append(arg); }
	if (scalar_loggers_.contains("K_Net"))	{ arg[0] = vars.K_Net;		scalar_loggers_.at("K_Net").append(arg); }

	auto comp_data = std::vector<double>(this->compartments_.size(), 0.0);

	for ( auto d : datasets )
	{
		auto data = d->get(vars);
		auto s = data.size();
		for (int i = 0; i < this->compartments_.size(); i++) {
			auto c = this->compartments_[i];
			if (c >= s) continue; // TODO: Actually fix this. How do we log B length vectors?
			comp_data[i] = data[c];
		}
		d->log_->append(comp_data);
	}

	files_.back().flush(H5F_SCOPE_LOCAL);
}

std::expected<std::unique_ptr<H5VarLogger>, std::error_code>
Runtime::MakeLogger(const Config::LoggerConfig& config, const allParameters& p, const std::filesystem::path& path)
{
	uint16_t buffer_depth_cnt = static_cast<uint16_t>(config.buffer_duration / config.period);

	std::vector<std::string> vars_to_watch;
	const auto vars_visitor = Config::overloaded
	{
		[&vars_to_watch](Config::All)
		{
			vars_to_watch.reserve(Introspection::varmap.size() + H5VarLogger::ScalarNames.size());
			for (auto& key : Introspection::varmap | std::views::keys)
			{
				vars_to_watch.push_back(key);
			}
			for (auto& var : H5VarLogger::ScalarNames) {
				vars_to_watch.push_back(var);
			}
		},
		[&vars_to_watch](const std::vector<std::string>& vars) { vars_to_watch = vars; },
	};
	rfl::visit(vars_visitor, config.vars);

	auto compartments = Config::ResolveCompartments(config.compartments, p);
	if (!compartments.has_value()) return std::unexpected(compartments.error());

	auto logger = std::make_unique<H5VarLogger>(config.period, vars_to_watch, compartments.value(), buffer_depth_cnt, path);

	for (auto policy_config : config.policies)
	{
		auto policy = MakePolicy(policy_config, p, compartments.value());
		if (policy.has_value())
		{
			logger->owned_policies_.emplace_back(std::move(policy.value()));
			logger->registerPolicy(logger->owned_policies_.back().get());
		}
	}

	return logger;
}
