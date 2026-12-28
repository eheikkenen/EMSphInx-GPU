#pragma once

#include <filesystem>
#include <fstream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace emsphinx::io {

namespace fs = std::filesystem;

// Stage each result on its destination filesystem. A rename publishes one
// complete file. Across files we can roll back errors, but not a power loss.
class OutputFiles {
	struct Entry {
		fs::path target, staged, backup;
		bool replaced = false;
	};
	std::vector<Entry> files;
	std::vector<fs::path> folders;
	bool keepBackups = false;

	static bool checkTarget(const fs::path& path) {
		const auto status = fs::symlink_status(path);
		if(!fs::exists(status)) return false;
		if(!fs::is_regular_file(status))
			throw std::runtime_error("output must be a regular file: " + path.string());
		// Test access without truncating or writing to the original.
		if(!std::ofstream(path, std::ios::binary | std::ios::app))
			throw std::runtime_error("cannot write output: " + path.string());
		return true;
	}

	fs::path stagingFolder(const fs::path& parent) {
		for(const auto& dir : folders)
			if(fs::equivalent(dir.parent_path(), parent)) return dir;
		std::random_device random;
		for(int attempt = 0; attempt < 16; ++attempt) {
			auto dir = parent / (".emsphinx-" + std::to_string(random()));
			if(!fs::create_directory(dir)) continue;
			folders.push_back(dir);
			fs::permissions(dir, fs::perms::owner_all);
			fs::create_directory(dir / "pending");
			fs::create_directory(dir / "previous");
			return dir;
		}
		throw std::runtime_error("cannot create staging directory in " + parent.string());
	}

public:
	OutputFiles() = default;
	OutputFiles(const OutputFiles&) = delete;
	OutputFiles& operator=(const OutputFiles&) = delete;

	// Close and check the stream before replacing an existing file.
	template<class Write>
	static void write(const fs::path& path, const std::vector<std::string>& inputs, Write writer) {
		OutputFiles files;
		std::ofstream out(files.add(path, inputs), std::ios::binary);
		writer(out);
		out.close();
		if(!out) throw std::runtime_error("failed to write " + path.string());
		files.publish();
	}

	~OutputFiles() {
		if(keepBackups) return;
		std::error_code ignored;
		for(const auto& dir : folders) fs::remove_all(dir, ignored);
	}

	// Reserve the exact filename so case sensitivity and extension-based
	// format selection match the destination, including on Windows.
	std::string add(const fs::path& path, const std::vector<std::string>& inputs = {}) {
		if(path.filename().empty()) throw std::runtime_error("missing output filename");
		const auto target = fs::canonical(fs::absolute(path).parent_path()) / path.filename();
		if(checkTarget(target)) {
			for(const auto& input : inputs)
				if(!input.empty() && fs::exists(input) && fs::equivalent(input, target))
					throw std::runtime_error("output would overwrite an input: " + target.string());
			for(const auto& file : files)
				if(fs::exists(file.target) && fs::equivalent(file.target, target))
					throw std::runtime_error("duplicate output: " + target.string());
		}
		const auto folder = stagingFolder(target.parent_path());
		const auto staged = folder / "pending" / target.filename();
		if(fs::exists(staged)) throw std::runtime_error("duplicate output: " + target.string());
		std::ofstream probe(staged, std::ios::binary);
		probe.close();
		if(!probe) throw std::runtime_error("cannot create output: " + target.string());
		files.push_back({target, staged, folder / "previous" / target.filename()});
		return staged.string();
	}

	void publish() {
		// Check every writer and preserve previous versions before the first rename.
		for(auto& file : files) {
			if(!fs::is_regular_file(file.staged) || fs::file_size(file.staged) == 0)
				throw std::runtime_error("missing or empty result for " + file.target.string());
			if(!checkTarget(file.target)) continue;
			fs::permissions(file.staged, fs::status(file.target).permissions());
			std::error_code error;
			fs::create_hard_link(file.target, file.backup, error);
			if(error) fs::copy_file(file.target, file.backup);
			file.replaced = true;
		}

		size_t done = 0;
		try {
			for(const auto& file : files) {
				fs::rename(file.staged, file.target);
				++done;
			}
		} catch(...) {
			std::string failed;
			while(done) {
				const auto& file = files[--done];
				std::error_code error;
				if(file.replaced) fs::rename(file.backup, file.target, error);
				else fs::remove(file.target, error);
				if(error) {
					keepBackups = true;
					failed += " " + file.target.string() + " (staging: " + file.staged.parent_path().string() + ")";
				}
			}
			if(keepBackups) throw std::runtime_error("could not restore outputs:" + failed);
			throw;
		}
	}
};

} // namespace emsphinx::io
