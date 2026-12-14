#pragma once

#include <dispatch/dispatch.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <filesystem>
#include <future>
#include <memory>
#include <string>
#include <system_error>
#include <vector>

namespace emsphinx::mac {

// Opening a referenced file can wait indefinitely for a macOS privacy
// decision. Only the probe can outlive a cancelled run. It owns a path,
// never touches wx, FFTW or HDF5, and cannot create or truncate files.
inline int probeFile(const std::string& path, bool output) {
	struct stat info;
	if(output) {
		auto parent = std::filesystem::path(path).parent_path();
		if(parent.empty()) parent = ".";
		if(::access(parent.c_str(), W_OK | X_OK) != 0) return errno;
		if(::lstat(path.c_str(), &info) != 0) return errno == ENOENT ? 0 : errno;
	} else if(::stat(path.c_str(), &info) != 0) return errno;
	if(!S_ISREG(info.st_mode)) return EINVAL;
	const int mode = output ? O_WRONLY | O_NOFOLLOW : O_RDONLY;
	const int fd = ::open(path.c_str(), mode | O_CLOEXEC | O_NONBLOCK | O_NOCTTY);
	if(fd < 0) return errno;
	const int error = ::fstat(fd, &info) != 0 ? errno : S_ISREG(info.st_mode) ? 0 : EINVAL;
	::close(fd);
	return error;
}

// One caller at a time, from the frame's worker. Bound outstanding probes
// even if the user repeatedly stops and retries an unresponsive volume.
class FileAccess {
	using Probe = int (*)(const std::string&, bool);
	using Task = std::packaged_task<int()>;
	struct Request {
		std::string path;
		bool output;
		std::future<int> result;
	};
	std::vector<Request> pending;
	Probe probe;

public:
	explicit FileAccess(Probe probe = probeFile) : probe(probe) {}

	// A fresh selection can grant access without waking an earlier open().
	// Retire that result but keep counting it against the outstanding limit.
	void selected(const std::string& path) {
		for(auto& item : pending)
			if(item.path == path) item.path.clear();
	}

	bool check(const std::string& path, bool output, const std::atomic<bool>& stop,
	           std::chrono::milliseconds timeout = std::chrono::seconds(15)) {
		using namespace std::chrono_literals;
		if(stop) return false;
		pending.erase(std::remove_if(pending.begin(), pending.end(), [](auto& request) {
			return request.result.wait_for(0ms) == std::future_status::ready;
		}), pending.end());
		auto request = std::find_if(pending.begin(), pending.end(), [&](const auto& item) {
			return item.path == path && item.output == output;
		});
		if(request == pending.end()) {
			if(pending.size() >= 4)
				throw std::runtime_error("macOS is still waiting for file access. Check for a permission prompt or reconnect the volume.");
			auto job = std::make_unique<Task>([path, output, probe = probe] { return probe(path, output); });
			pending.push_back({path, output, job->get_future()});
			request = pending.end() - 1;
			dispatch_async_f(dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), job.release(), [](void* context) {
				std::unique_ptr<Task> task(static_cast<Task*>(context));
				(*task)();
			});
		}

		const auto deadline = std::chrono::steady_clock::now() + timeout;
		while(request->result.wait_for(50ms) != std::future_status::ready) {
			if(stop) return false;
			if(std::chrono::steady_clock::now() >= deadline)
				throw std::system_error(ETIMEDOUT, std::generic_category(), path);
		}
		auto result = std::move(request->result);
		pending.erase(request);
		const int error = result.get();
		if(stop) return false;
		if(error) throw std::system_error(error, std::generic_category(), path);
		return true;
	}
};

} // namespace emsphinx::mac
