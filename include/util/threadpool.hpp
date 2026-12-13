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

#pragma once

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <exception>
#include <functional>
#include <mutex>
#include <queue>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

class ThreadPool {
	using Task = std::function<void(size_t)>;
	std::vector<std::thread> workers;
	std::queue<Task> tasks;
	mutable std::mutex mutex;
	mutable std::condition_variable finished;
	std::condition_variable ready;
	mutable std::exception_ptr failure;
	size_t active = 0;
	bool closing = false;

	bool idle() const { return tasks.empty() && !active; }

	void run(size_t id) {
		for(;;) {
			Task task;
			{
				std::unique_lock<std::mutex> lock(mutex);
				ready.wait(lock, [&] { return closing || !tasks.empty(); });
				if(tasks.empty()) return;
				task = std::move(tasks.front());
				tasks.pop();
				++active;
			}
			std::exception_ptr error;
			try { task(id); }
			catch(...) { error = std::current_exception(); }
			task = {}; // Release captured resources before reporting completion.
			std::lock_guard<std::mutex> lock(mutex);
			if(error && !failure) failure = error;
			--active;
			if(idle()) finished.notify_all();
		}
	}

	void join() {
		{
			std::lock_guard<std::mutex> lock(mutex);
			closing = true;
		}
		ready.notify_all();
		for(auto& worker : workers) worker.join();
	}

	void reportFailure() const {
		if(failure) std::rethrow_exception(std::exchange(failure, nullptr));
	}

	public:
		static size_t Concurrency() { return std::max<size_t>(1, std::thread::hardware_concurrency()); }

		explicit ThreadPool(size_t count = Concurrency()) {
			if(!count) throw std::invalid_argument("thread pool needs at least one worker");
			workers.reserve(count);
			try {
				for(size_t i = 0; i < count; ++i) workers.emplace_back([this, i] { run(i); });
			} catch(...) {
				join(); // A later thread failed to start. Join those already running.
				throw;
			}
		}

		ThreadPool(const ThreadPool&) = delete;
		ThreadPool& operator=(const ThreadPool&) = delete;
		~ThreadPool() { join(); }

		void schedule(Task task) {
			{
				std::lock_guard<std::mutex> lock(mutex);
				tasks.push(std::move(task));
			}
			ready.notify_one();
		}

		size_t size() const { return workers.size(); }

		size_t items() const {
			std::lock_guard<std::mutex> lock(mutex);
			return tasks.size() + active;
		}

		// Drop queued tasks, leaving running jobs to finish.
		void clear() {
			std::queue<Task> discarded;
			std::lock_guard<std::mutex> lock(mutex);
			tasks.swap(discarded);
			if(idle()) finished.notify_all();
		}

		// The first completed wait reports the first worker exception.
		template<class Rep, class Period>
		bool waitAll(std::chrono::duration<Rep, Period> timeout) const {
			std::unique_lock<std::mutex> lock(mutex);
			if(!finished.wait_for(lock, timeout, [&] { return idle(); })) return false;
			reportFailure();
			return true;
		}

		void waitAll() const {
			std::unique_lock<std::mutex> lock(mutex);
			finished.wait(lock, [&] { return idle(); });
			reportFailure();
		}
};
