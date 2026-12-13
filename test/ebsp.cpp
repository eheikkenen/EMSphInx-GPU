// Check both Oxford headers, unordered offsets and a partially filled last batch.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include "modality/ebsd/pattern.hpp"

namespace {
template<class T>
void write(std::ofstream& out, T value) {
	out.write(reinterpret_cast<const char*>(&value), sizeof(value));
}

bool check(bool version4) {
	const char* path = version4 ? "v4.ebsp" : "v3.ebsp";
	{
		std::ofstream out(path, std::ios::binary);
		write<int64_t>(out, version4 ? -4 : -3);
		if(version4) write<uint8_t>(out, 0);
		const uint64_t start = out.tellp() + std::streamoff(2 * sizeof(uint64_t));
		write(out, start + 16 + 6 + 18);
		write(out, start);
		for(int i = 0; i < 2; ++i) {
			write<uint32_t>(out, 0); // padding
			write<uint32_t>(out, 2); // height
			write<uint32_t>(out, 3); // width
			write<uint32_t>(out, 6); // bytes
			out.write(i ? "second" : "first!", 6);
			write<uint8_t>(out, 1);
			write<double>(out, i);
			write<uint8_t>(out, 1);
			write<double>(out, 0);
		}
	}
	emsphinx::ebsd::OxfordPatternFile file(path);
	if(file.readCount({1, 0}) != 2 || file.readCount({0, 1}) != 1 ||
	   file.readCount({0, 0}) != 0 || file.readCount({1}) != 2) return false;
	char buffer[18] = {};
	std::vector<double> x, y;
	auto indices = file.extract(buffer, 3, &x, &y);
	return indices == std::vector<size_t>{1, 0} && x == std::vector<double>{0, 1}
	    && y == std::vector<double>{0, 0} && std::string(buffer, 12) == "first!second"
	    && file.extract(buffer, 1).empty();
}
}

int main() {
	if(check(false) && check(true)) return 0;
	std::cerr << "Unexpected Oxford pattern order, coordinates or final batch size\n";
	return 1;
}
