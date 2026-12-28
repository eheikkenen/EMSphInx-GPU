#include "util/output_files.hpp"
#include "util/png.hpp"
#include "util/sysnames.hpp"
#include <iostream>

namespace fs = std::filesystem;
using emsphinx::io::OutputFiles;

namespace {
void check(bool value, const char* message) {
	if(!value) throw std::runtime_error(message);
}

template<class F> void expectError(F action) {
	try { action(); }
	catch(const std::runtime_error&) { return; }
	throw std::runtime_error("expected an output error");
}

std::string read(const fs::path& file) {
	// The PNG signature includes CRLF and Ctrl-Z, both special in Windows text mode.
	std::ifstream input(file, std::ios::binary);
	return {std::istreambuf_iterator<char>(input), {}};
}

void exercise(const fs::path& dir) {
	const unsigned char pixel[] = {15, 135, 225, 255};
	for(unsigned channels = 1; channels <= 4; ++channels) {
		const auto png = dir / "pixel.png";
		emsphinx::png::write(pixel, 1, 1, channels, png.string());
		check(read(png).substr(0, 8) == "\x89PNG\r\n\x1a\n", "invalid PNG signature");
	}
	expectError([&] { emsphinx::png::write(pixel, 1, 1, 3, dir.string()); });
	const auto data = dir / "scan.h5";
	const auto map = dir / "images" / "map.png";
	const auto nested = (dir / "data cache" / "subdir").string();
	const auto folder = buildFolder(nested);
	check(folder.back() == getPathSep() && fs::is_directory(folder), "failed to create data folder");
	check(buildFolder(folder) == folder, "repeated folder creation changed the path");
	check(!fileExists(data.string()) && fileSize(data.string()) == -1, "missing input appears valid");
	fs::create_directory(map.parent_path());
	std::ofstream(data) << "previous";
	expectError([&] { OutputFiles::write(data, {data.string()}, [](auto& out) {out << "same file";}); });
	expectError([&] {
		OutputFiles::write(data, {}, [](auto& out) {
			out << "incomplete";
			out.setstate(std::ios::badbit);
		});
	});
	check(read(data) == "previous", "failed write replaced the old file");
	check(fileExists(data.string()) && fileSize(data.string()) == 8, "incorrect input size");
	{
		OutputFiles files;
		const auto staged = files.add(data);
		check(fs::path(staged).extension() == ".h5", "writer lost file extension");
		std::ofstream(staged) << "cancelled";
		files.add(map);
		check(read(data) == "previous" && !fs::exists(map), "preflight modified the outputs");
	} // Simulate cancellation or an exception before publication.
	check(read(data) == "previous" && fs::is_empty(map.parent_path()), "failed to clean up on cancel");
	{
		OutputFiles files;
		expectError([&] { files.add(dir / "missing" / "result"); });
		expectError([&] { files.add(map.parent_path()); });
		expectError([&] { files.add(data, {data.string()}); });
		std::ofstream(files.add(data)) << "incomplete";
		files.add(map);
		expectError([&] { files.add(map.parent_path() / "." / map.filename()); });
		expectError([&] { files.publish(); }); // One writer left an empty file.
	}
	check(read(data) == "previous" && !fs::exists(map), "partial result published");
	{
		OutputFiles files;
		std::ofstream(files.add(data)) << "updated";
		std::ofstream(files.add(map)) << "image";
		files.publish();
	}
	check(read(data) == "updated" && read(map) == "image", "missing new output");
	{
		OutputFiles files;
		std::ofstream(files.add(data)) << "newer";
		std::ofstream(files.add(map)) << "replacement";
		fs::remove(map);
		fs::create_directory(map); // Destination changed during indexing.
		expectError([&] { files.publish(); });
	}
	check(read(data) == "updated" && fs::is_directory(map), "replaced an invalid destination");
	for(const auto& item : fs::recursive_directory_iterator(dir))
		check(item.path().filename().string().find(".emsphinx-") != 0, "staging directory leaked");
}
}

int main() {
	const auto dir = fs::current_path() / ("output test " + std::to_string(std::random_device{}()));
	try {
		check(fs::create_directory(dir), "could not create test folder");
		exercise(dir);
		fs::remove_all(dir);
	} catch(const std::exception& ex) {
		std::cerr << ex.what() << '\n';
		return 1;
	}
}
