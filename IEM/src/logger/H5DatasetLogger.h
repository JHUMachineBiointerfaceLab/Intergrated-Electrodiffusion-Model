#pragma once

#include <vector>

#include <H5Cpp.h>

#include "definitions.h"
#include "ILogger.h"

template <typename T>
class H5DatasetLogger
{
public:
	H5DatasetLogger(H5::H5File *file, std::string name, std::vector<hsize_t> sample_dims, hsize_t nChunk = 128);
	~H5DatasetLogger();

	hsize_t length();
	void append(std::vector<T>& data);

	void changeFile(H5::H5File *file);

	void close();

private:
	H5::H5File *file_;	/// The file that contains this dataset
	std::string name_;	/// The dataset name, or the H5 path
	std::vector<hsize_t> sample_dims_;	/// Number of state variables to save. This will be the number of columns
	hsize_t nChunk_;	///

	H5::DataSet dset;

	inline H5::PredType H5Type();
};