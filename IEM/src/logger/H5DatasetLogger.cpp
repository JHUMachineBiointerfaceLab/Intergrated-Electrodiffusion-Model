#include "H5DatasetLogger.h"

using namespace H5;

template <typename T>
H5DatasetLogger<T>::H5DatasetLogger(H5File *file, std::string name, std::vector<hsize_t> sample_dims, hsize_t nChunk)
	: file_(file), 
	  name_(std::move(name)), 
	  sample_dims_(std::move(sample_dims)), 
	  nChunk_(nChunk)
{
	this->changeFile(file_);
};

template <typename T>
H5DatasetLogger<T>::~H5DatasetLogger()
{
	close();
}

template <typename T>
void H5DatasetLogger<T>::close()
{
	dset.close();
}

template <typename T>
void H5DatasetLogger<T>::append(std::vector<T>& data)
{
	const hsize_t len = length();
	const int rank = 1 + sample_dims_.size();

	std::vector<hsize_t> new_dims(sample_dims_);
	new_dims.insert(new_dims.begin(), len + 1);
	H5Dset_extent(dset.getId(), new_dims.data());

	DataSpace filespace = dset.getSpace();
	std::vector<hsize_t> start(rank, 0);
	start[ 0 ] = len;
	std::vector<hsize_t> count(sample_dims_);
	count.insert(count.begin(), 1);

	filespace.selectHyperslab(H5S_SELECT_SET, count.data(), start.data());
	DataSpace memspace(rank, count.data());

	dset.write(data.data(), H5Type(), memspace, filespace);
}

template <typename T>
hsize_t H5DatasetLogger<T>::length()
{
	DataSpace dspace = dset.getSpace();

	int rank = dspace.getSimpleExtentNdims();
	std::vector<hsize_t> dims(rank);
	dspace.getSimpleExtentDims(dims.data(), NULL);

	return dims[ 0 ];
}

template <typename T>
void H5DatasetLogger<T>::changeFile(H5File *file)
{
	// Clean up the current dataset
	if (file != this->file_)
	{
		this->close();

		// Track the new file
		this->file_ = file;
	}

	// Create a new Dataset in the new file
	const int expected_rank = 1 + sample_dims_.size();

	htri_t exists = H5Lexists(file->getId(), name_.c_str(), H5P_DEFAULT);
	if (exists < 0) throw std::runtime_error("H5DatasetLogger::changeFile: H5Lexists failed");

	if (exists > 0)
	{
		// The datasets already exists, so we should append to it
		dset = file_->openDataSet(name_);
		DataSpace existing_space = dset.getSpace();

		const int actual_rank = existing_space.getSimpleExtentNdims();
		if (actual_rank != expected_rank)
			throw std::runtime_error("Existing dataset has incompatible rank: " + name_);
	}
	else
	{
		auto rank = expected_rank;

		std::vector<hsize_t> start_dims(sample_dims_);
		start_dims.insert(start_dims.begin(), 0);

		std::vector<hsize_t> max_dims(start_dims);
		max_dims[ 0 ] = H5S_UNLIMITED;

		DataSpace space(rank, start_dims.data(), max_dims.data());

		DSetCreatPropList dcpl;
		std::vector<hsize_t> chunk(start_dims);
		chunk[ 0 ] = nChunk_;
		dcpl.setChunk(rank, chunk.data());

		dset = file_->createDataSet(name_, H5Type(), space, dcpl);
	}
}

template <>
PredType H5DatasetLogger<double>::H5Type()
{
	return PredType::NATIVE_DOUBLE;
}

template <>
PredType H5DatasetLogger<int>::H5Type()
{
	return PredType::NATIVE_INT;
}

template class H5DatasetLogger<double>;
template class H5DatasetLogger<int>;
