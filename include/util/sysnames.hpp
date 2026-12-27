/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                     *
 * Copyright (c) 2019-2019, De Graef Group, Carnegie Mellon University *
 * All rights reserved.                                                *
 *                                                                     *
 * Author: William C. Lenthe                                           *
 *                                                                     *
 * This package is free software; you can redistribute it and/or       *
 * modify it under the terms of the GNU General Public License as      *
 * published by the Free Software Foundation; either version 2 of the  *
 * License, or (at your option) any later version.                     *
 *                                                                     *
 * This program is distributed in the hope that it will be useful,     *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of      *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the       *
 * GNU General Public License for more details.                        *
 *                                                                     *
 * You should have received a copy of the GNU General Public License   *
 * along with this program; if not, check the Free Software Foundation *
 * website: <https://www.gnu.org/licenses/old-licenses/gpl-2.0.html>   *
 *                                                                     *
 *                                                                     *
 * Interested in a commercial license? Contact:                        *
 *                                                                     *
 * Center for Technology Transfer and Enterprise Creation              *
 * 4615 Forbes Avenue, Suite 302                                       *
 * Pittsburgh, PA 15213                                                *
 *                                                                     *
 * phone. : 412.268.7393                                               *
 * email  : innovation@cmu.edu                                         *
 * website: https://www.cmu.edu/cttec/                                 *
 *                                                                     *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#pragma once

#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>

inline char getPathSep() {
	return static_cast<char>(std::filesystem::path::preferred_separator);
}

// Directory helpers historically return a path with a trailing separator.
inline std::string buildFolder(const std::string& dir) {
	if(dir.empty()) throw std::invalid_argument("empty data folder");
	std::filesystem::path folder(dir);
	std::filesystem::create_directories(folder);
	return (folder / "").make_preferred().string();
}

inline bool fileExists(const std::string& name) {
	std::error_code error;
	return std::filesystem::is_regular_file(name, error);
}

inline std::int64_t fileSize(const std::string& name) {
	std::error_code error;
	const auto size = std::filesystem::file_size(name, error);
	if(error || size > std::uintmax_t(std::numeric_limits<std::int64_t>::max())) return -1;
	return static_cast<std::int64_t>(size);
}

inline std::int64_t fileSize(const char* name) {
	return fileSize(std::string(name));
}

#if defined(_WIN32) && !defined(__CYGWIN__)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <lmcons.h>
#include <shlobj.h>

inline std::string getUserName() {
	char name[UNLEN + 1];
	DWORD count = sizeof(name);
	if(!GetUserNameA(name, &count)) throw std::runtime_error("GetUserName failed");
	return name;
}

inline std::string getComputerName() {
	char name[MAX_COMPUTERNAME_LENGTH + 1];
	DWORD count = sizeof(name);
	if(!GetComputerNameA(name, &count)) throw std::runtime_error("GetComputerName failed");
	return name;
}

inline std::string getWindowsDataDir(int id) {
	char path[MAX_PATH];
	if(FAILED(SHGetFolderPathA(nullptr, id, nullptr, 0, path))) throw std::runtime_error("SHGetFolderPath failed");
	return buildFolder(path);
}

// Installed memory in bytes, or 0 if it is unknown.
inline double physicalMemory() {
	MEMORYSTATUSEX status{};
	status.dwLength = sizeof(status);
	return GlobalMemoryStatusEx(&status) ? double(status.ullTotalPhys) : 0;
}

inline std::string getSharedDataDir() { return getWindowsDataDir(CSIDL_COMMON_APPDATA); }
inline std::string getUserDataDir() { return getWindowsDataDir(CSIDL_LOCAL_APPDATA); }

#else
#include <cerrno>
#include <pwd.h>
#include <unistd.h>
#include <vector>

namespace emsphinx::detail {
inline std::string accountField(bool home) {
	std::vector<char> buffer(1024);
	struct passwd entry{}, *record = nullptr;
	int status;
	while((status = getpwuid_r(getuid(), &entry, buffer.data(), buffer.size(), &record)) == ERANGE)
		buffer.resize(buffer.size() * 2);
	if(status || !record) throw std::runtime_error("could not read user account");
	if(home) return entry.pw_dir;
	return entry.pw_gecos && *entry.pw_gecos ? entry.pw_gecos : entry.pw_name;
}
}

inline std::string getUserName() { return emsphinx::detail::accountField(false); }

inline std::string getComputerName() {
	char name[256]{};
	if(gethostname(name, sizeof(name) - 1)) throw std::runtime_error("gethostname failed");
	return name;
}

// Installed memory in bytes, or 0 if it is unknown.
inline double physicalMemory() {
	const double pages = double(sysconf(_SC_PHYS_PAGES)), size = double(sysconf(_SC_PAGESIZE));
	return pages > 0 && size > 0 ? pages * size : 0;
}

inline std::string getUserDataDir() {
	if(const char* dir = std::getenv("XDG_DATA_HOME"); dir && *dir) return buildFolder(dir);
	const char* home = std::getenv("HOME");
	std::filesystem::path path(home && *home ? home : emsphinx::detail::accountField(true));
#ifdef __APPLE__
	return buildFolder((path / "Library" / "Application Support").string());
#else
	return buildFolder((path / ".local" / "share").string());
#endif
}

inline std::string getSharedDataDir() { return getUserDataDir(); }
#endif

inline std::string getAppDataDir(const std::string& app = "EMSphInx") {
	return buildFolder(getSharedDataDir() + app);
}

inline std::string getUserAppDataDir(const std::string& app = "EMSphInx") {
	return buildFolder(getUserDataDir() + app);
}
