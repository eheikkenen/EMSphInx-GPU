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

#include "util/threadpool.hpp"
#include <atomic>
#include <future>
#include <iostream>
#include <string>

int main() {
	using namespace std::chrono_literals;
	try {
		ThreadPool empty(0);
		return 1;
	} catch(const std::invalid_argument&) {}

	// Hold each worker at a gate so timeout and cancellation tests do not
	// depend on sleeping for an exact number of milliseconds.
	std::promise<void> gate, running;
	auto release = gate.get_future().share();
	std::atomic<size_t> started{0}, completed{0};
	std::atomic<bool> unexpected{false};
	{
		ThreadPool pool(4);
		for(size_t i = 0; i < pool.size(); ++i) {
			pool.schedule([&](size_t id) {
				if(id >= pool.size()) unexpected = true;
				if(++started == pool.size()) running.set_value();
				release.wait();
				++completed;
			});
		}
		const bool ready = running.get_future().wait_for(10s) == std::future_status::ready;
		pool.schedule([&](size_t) { unexpected = true; });
		const bool pending = pool.items() == pool.size() + 1 && !pool.waitAll(1ms);
		pool.clear();
		gate.set_value();
		pool.waitAll();
		if(!ready || !pending || pool.items() || unexpected || completed != pool.size()) {
			std::cerr << "pending or active work was mishandled\n";
			return 1;
		}

		pool.schedule([](size_t) { throw std::runtime_error("worker failed"); });
		try {
			pool.waitAll();
			return 1;
		} catch(const std::runtime_error& ex) {
			if(std::string(ex.what()) != "worker failed") return 1;
		}
		// The pool remains usable after a failure. Destruction drains all work.
		for(size_t i = 0; i < 32; ++i) pool.schedule([&](size_t) { ++completed; });
	}
	return completed == 36 ? 0 : 1;
}
