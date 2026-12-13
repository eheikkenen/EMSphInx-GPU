#pragma once

#include <H5Cpp.h>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace emsphinx::io {

// A failed disk write can leave the bundled HDF5 library unable to close
// the file, even on process exit. Build the image with the memory driver
// and let a checked stream handle storage errors after HDF5 has closed.
template<class Write>
void writeHdf5(const std::string& path, Write write) {
	std::vector<char> image;
	{
		H5::FileAccPropList access;
		access.setCore(1024 * 1024, false);
		H5::H5File file(path, H5F_ACC_TRUNC, H5::FileCreatPropList::DEFAULT, access);
		write(file);
		file.flush(H5F_SCOPE_GLOBAL);
		const auto bytes = H5Fget_file_image(file.getId(), nullptr, 0);
		if(bytes <= 0) throw std::runtime_error("cannot measure HDF5 result: " + path);
		image.resize(static_cast<size_t>(bytes));
		if(H5Fget_file_image(file.getId(), image.data(), image.size()) != bytes)
			throw std::runtime_error("cannot export HDF5 result: " + path);
		file.close();
	}
	std::ofstream output(path, std::ios::binary);
	output.write(image.data(), image.size());
	output.close();
	if(!output) throw std::runtime_error("failed to write HDF5: " + path);
}

} // namespace emsphinx::io
