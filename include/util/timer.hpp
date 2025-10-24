/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                     *
 * Copyright (c) 2019, William C. Lenthe                               *
 * All rights reserved.                                                *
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
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef _TIMER_HPP_
#define _TIMER_HPP_

#include <chrono>
#include <ostream>

namespace Timer {
	struct Timer {
		std::chrono::high_resolution_clock::time_point tp;
		Timer() : tp(std::chrono::high_resolution_clock::now()) {}

		//@brief      : compute time since previous call (or construction)
		//@param reset: should the reference time be reset
		//@return     : time in seconds
		double poll(const bool reset = true) {
			auto now = std::chrono::high_resolution_clock::now();
			std::chrono::duration<double> elapsed = now - tp;
			if(reset) set(now);
			return elapsed.count();
		}

		//@brief    : set the reference time
		//@param ref: reference time point
		void set(const std::chrono::high_resolution_clock::time_point ref = std::chrono::high_resolution_clock::now()) {tp = ref;}

		//@brief   : print a number of seconds formatted nicely as dy:hr:mn:sc
		//@param s : number of seconds
		//@param os: ostream to print to
		static void PrintSeconds(const double s, std::ostream& os) {
			//std::gmtime is creating a null pointer sometimes...
			// const time_t iSec = (time_t) s;//get number of complete seconds
			// std::tm* pTm = std::gmtime(&iSec);//format
			uint64_t tm_sec = (uint64_t) s;
			constexpr uint64_t year_s = 31536000ULL;
			constexpr uint64_t day_s = 86400ULL;
			constexpr uint64_t hour_s = 3600ULL;
			constexpr uint64_t min_s = 60ULL;

			const auto tm_year = tm_sec / year_s;
			tm_sec -= tm_year * year_s;
			const auto tm_yday = tm_sec / day_s;
			tm_sec -= tm_yday * day_s;
			const auto tm_hour = tm_sec / hour_s;
			tm_sec -= tm_hour * hour_s;
			const auto tm_min = tm_sec / min_s;
			tm_sec -= tm_min  * min_s;

			if (tm_yday > 0) {
				os << tm_yday << ':';
				if(tm_hour < 10) os << '0';
				os << tm_hour << ':';
				if(tm_min  < 10) os << '0';
				os << tm_min  << ':';
				if(tm_sec  < 10) os << '0';
				os << tm_sec;
			} else if(tm_hour > 0) {
				os << tm_hour << ':';
				if(tm_min  < 10) os << '0';
				os << tm_min  << ':';
				if(tm_sec  < 10) os << '0';
				os << tm_sec;
			} else if(tm_min  > 0) {
				os << tm_min  << ':';
				if(tm_sec  < 10) os << '0';
				os << tm_sec;
			} else {
				os << tm_sec  << 's';
			}
		}
	};
}

#endif//TIMER_TIMER_HPP_
