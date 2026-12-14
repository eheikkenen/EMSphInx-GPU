#include "wx/MacFileAccess.h"
#include <fstream>
#include <iostream>

using namespace std::chrono_literals;
using emsphinx::mac::FileAccess;

namespace {

void require(bool condition, const char* message) {
	if(!condition) throw std::runtime_error(message);
}

template<class Check> void expectError(int code, Check check) {
	try {
		check();
	} catch(const std::system_error& error) {
		if(error.code().value() == code) return;
		throw;
	}
	throw std::runtime_error("expected a file access error");
}

void testFiles() {
	std::atomic<bool> stop{false};
	FileAccess access;
	const std::string path = "scan β.h5";
	std::ofstream(path) << "previous";
	require(access.check(path, false, stop), "readable input rejected");
	require(access.check(path, true, stop), "writable output rejected");
	std::string value;
	std::ifstream(path) >> value;
	require(value == "previous", "probe damaged an existing output");
	require(access.check("new.h5", true, stop), "new output rejected");
	expectError(ENOENT, [&] { access.check("new.h5", false, stop); });
	expectError(ENOENT, [&] { access.check("missing/result.h5", true, stop); });
	expectError(EINVAL, [&] { access.check(".", false, stop); });
	expectError(EINVAL, [&] { access.check(".", true, stop); });
}

// Simulate a system call that outlives the scan and even the window.
// No real macOS permissions or user interaction are needed.
std::atomic<int> calls{0};
std::atomic<bool> stop{false};
std::promise<void> release, finished;
int blocked(const std::string& path, bool) {
	if(path != "blocked") return 0;
	if(++calls != 1) return 0; // File selected while the first request is still waiting.
	stop = true;
	release.get_future().wait_for(5s); // Also bound the test in case of a joining destructor.
	finished.set_value();
	return EACCES;
}

void testBlocked() {
	{
		FileAccess access(blocked);
		require(!access.check("blocked", false, stop, 2s), "Stop ignored while opening");
		stop = false;
		expectError(ETIMEDOUT, [&] { access.check("blocked", false, stop, 50ms); });
		require(calls == 1, "retry duplicated the pending request");
		require(access.check("another scan", false, stop), "cancelled check blocked a different scan");
		access.selected("blocked");
		require(access.check("blocked", false, stop, 2s) && calls == 2, "selection reused a stale request");
	}
	auto complete = finished.get_future();
	require(complete.wait_for(0ms) == std::future_status::timeout, "destructor waited for blocked probe");
	release.set_value();
	require(complete.wait_for(2s) == std::future_status::ready, "late probe failed");
}

} // namespace

int main() {
	try {
		testFiles();
		testBlocked();
	} catch(const std::exception& error) {
		std::cerr << error.what() << '\n';
		return 1;
	}
}
