#include "util/png.hpp"
#include <fstream>
#include <limits>
#include <stdexcept>

#define MINIZ_NO_STDIO
#define MINIZ_NO_TIME
#define MINIZ_NO_ZLIB_APIS
#include "miniz/miniz.c"

namespace emsphinx::png {

void EncodedImage::Deleter::operator()(char* bytes) const noexcept {
	mz_free(bytes);
}

EncodedImage encode(const void* pixels, std::size_t width, std::size_t height, std::size_t channels) {
	// miniz computes its row size and initial buffer capacity in signed ints.
	constexpr std::size_t limit = std::numeric_limits<int>::max() - 57;
	if(!pixels || !width || !height || !channels || channels > 4 ||
	   width > limit / channels || height > limit / (1 + width * channels))
		throw std::invalid_argument("invalid PNG dimensions or pixel buffer");
	EncodedImage image;
	image.bytes.reset(static_cast<char*>(tdefl_write_image_to_png_file_in_memory_ex(
		pixels, static_cast<int>(width), static_cast<int>(height), static_cast<int>(channels),
		&image.size, MZ_BEST_COMPRESSION, MZ_FALSE)));
	if(!image.bytes) throw std::runtime_error("failed to create PNG image");
	return image;
}

void write(const void* pixels, std::size_t width, std::size_t height, std::size_t channels, const std::string& path) {
	const auto image = encode(pixels, width, height, channels);
	std::ofstream output(path, std::ios::binary);
	output.write(image.bytes.get(), image.size);
	output.close();
	if(!output) throw std::runtime_error("failed to write PNG: " + path);
}

}
