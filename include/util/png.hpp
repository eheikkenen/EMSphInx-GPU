#pragma once

#include <cstddef>
#include <memory>
#include <string>

namespace emsphinx::png {

struct EncodedImage {
	struct Deleter { void operator()(char* bytes) const noexcept; };
	std::unique_ptr<char, Deleter> bytes;
	std::size_t size = 0;
};

// Interleaved 8-bit grayscale, grayscale with alpha, RGB or RGBA pixels.
EncodedImage encode(const void* pixels, std::size_t width, std::size_t height, std::size_t channels);
void write(const void* pixels, std::size_t width, std::size_t height, std::size_t channels, const std::string& path);

}
