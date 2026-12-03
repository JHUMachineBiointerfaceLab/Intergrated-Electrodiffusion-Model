/* Fiber Modeling
File: dataManagement.cpp
Author: Grace Foxworthy
*/

#include <string>
#include <fstream>

#include <cereal/archives/json.hpp>
#include <cereal/types/vector.hpp>

#include "definitions.h"
#include "dataManagement.h"


std::string cerealizeAxonPatternToJSON(fiberProperties fiber) {
	std::stringstream os;
	{
		cereal::JSONOutputArchive archive_out(os);
		archive_out(CEREAL_NVP(fiber));
	}
	std::string json_str = os.str();

	return json_str;
};


