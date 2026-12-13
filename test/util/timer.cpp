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

#include "util/timer.hpp"
#include <iostream>
#include <sstream>

int main() {
	using Clock = std::chrono::high_resolution_clock;
	using Seconds = std::chrono::duration<double>;
	Timer::Timer timer;
	// Check the recorded interval against the surrounding clock reads.
	// Sleep duration varies with scheduling, particularly during parallel tests.
	for(int ms = 8; ms < 4096; ms *= 2) {
		const auto start = Clock::now() - std::chrono::milliseconds(ms);
		timer.set(start);
		const auto before = Clock::now();
		const double elapsed = timer.poll(false);
		const auto after = Clock::now();
		if(elapsed < Seconds(before - start).count() || elapsed > Seconds(after - start).count() || timer.tp != start) {
			std::cerr << "wrong interval for " << ms << " ms\n";
			return 1;
		}
		const double reset = timer.poll();
		if(reset != Seconds(timer.tp - start).count() || timer.tp < after) return 1;
	}
	std::ostringstream text;
	Timer::Timer::PrintSeconds(90061, text);
	return text.str() == "1:01:01:01" ? 0 : 1;
}
