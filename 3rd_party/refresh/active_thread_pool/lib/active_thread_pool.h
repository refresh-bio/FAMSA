#pragma once

#include <cinttypes>
#include <thread>
#include <vector>
#include <chrono>
#include <atomic>
#include <exception>
#include <mutex>
#include <array>
#include <functional>
#include <string>
#include <future>
#include <cstdlib>
#include <bit>
#include <semaphore>
#include <memory>

#if defined(__ARM_ACLE) || defined(__arm__) || defined(__aarch64__)
#include <arm_acle.h>
#endif

//#define REFRESH_ATP_DEBUG
//#define REFRESH_ATP_STATS

//#define REFRESH_ATP_LAUNCH_PROFILE
//#define REFRESH_ATP_TASK_CALL_PROFILE

#ifdef REFRESH_ATP_DEBUG
#include <iostream>
#endif

namespace refresh 
{
	namespace threads
	{
		namespace utils
		{
			// *********************************************************************
			inline void noop()
			{
#if defined(_WIN32)
				_mm_pause();
#elif defined(__aarch64__) || defined(__arm__)
				// GCC / Clang na ARM / ARM64
#if defined(__CC_ARM) || defined(__ARMCC_VERSION)
				__yield();
#else
				asm volatile("yield" ::: "memory");
#endif
#elif defined(__wasm__) || defined(ARCH_WASM)
				std::this_thread::yield();
#else
				__builtin_ia32_pause();
				//			_mm_pause();
#endif
			}

			// *********************************************************************
			inline std::thread default_thread_factory(std::function<void()> f)
			{
				return std::thread(std::move(f));
			}

			// *********************************************************************
			class spin_mutex
			{
				std::atomic_flag a_lock{};

			public:
				// *********************************************************************
				void lock()
				{
					while (a_lock.test_and_set(std::memory_order_acquire))
						while (a_lock.test(std::memory_order_relaxed))
							;
				}

				// *********************************************************************
				void lock_with_noop()
				{
					while (a_lock.test_and_set(std::memory_order_acquire))
						while (a_lock.test(std::memory_order_relaxed))
							utils::noop();
				}

				// *********************************************************************
				void unlock()
				{
					a_lock.clear();
				}

				void set()
				{
					a_lock.test_and_set(std::memory_order_release);
				}
			};

			// *********************************************************************
			template <typename T = int32_t>
			class spin_barrier
			{
				alignas(64) const T initial;
				alignas(64) std::atomic<T> count;
				alignas(64) std::atomic<T> generation;

			public:
				explicit spin_barrier(int count)
					: initial(count), count(count), generation(0)
				{
				}

				template <typename F>
				void arrive_and_wait(F&& on_completion)
				{
					T gen = generation.load(std::memory_order_acquire);
					if (count.fetch_sub(1, std::memory_order_acq_rel) == 1)
					{
						on_completion();
						count.store(initial, std::memory_order_release);
						generation.fetch_add(1, std::memory_order_acq_rel);
					}
					else
					{
						while (generation.load(std::memory_order_acquire) == gen)
							utils::noop();
					}
				}

				void arrive_and_wait()
				{
					arrive_and_wait([] {});
				}

				void wait()
				{
					T gen = generation.load(std::memory_order_acquire);
					while (generation.load(std::memory_order_acquire) == gen)
						utils::noop();
				}
			};

			// *********************************************************************
			// Two-level (NUMA / L3-domain aware) spin barrier.
			//
			// Threads are pinned to "groups" (e.g. one group per CCD/L3 domain).
			// Synchronization inside a group only touches that group's own,
			// cache-line-padded atomics - cheap, traffic stays local to that
			// domain. Only one "representative" thread per group ever touches
			// the top-level atomics, so cross-group (cross-CCD / Infinity-Fabric)
			// traffic drops from O(active_threads) participants per round-trip
			// to O(no_groups).
			//
			// Usage:
			//   hierarchical_spin_barrier<> bar(active_threads, max_groups);
			//   // once, from each participating thread, before its first
			//   // arrive_and_wait():
			//   bar.register_thread(my_ccd_id);
			//   ...
			//   bar.arrive_and_wait([&]{ /* runs exactly once per round */ });
			//
			// NOTE: which group a thread belongs to is remembered in a
			// thread_local set by register_thread(), so arrive_and_wait() needs
			// no group argument (same call sites as plain spin_barrier). That
			// thread_local is per (class, T), so at most one *live*
			// hierarchical_spin_barrier<T> should be in use by a given thread
			// at a time. Fine for a single barrier per run (e.g. MSTPrim); if
			// several live instances ever need to share threads, replace the
			// thread_local with a lookup keyed by `this`.
			template <typename T = int32_t>
			class hierarchical_spin_barrier
			{
				struct alignas(64) group_state_t
				{
					std::atomic<T> initial{ 0 };   // finalized once, right after registration
					std::atomic<T> count{ 0 };
					std::atomic<T> generation{ 0 };
				};

				const int total_count;
				const int max_groups;

				std::unique_ptr<group_state_t[]> groups;

				alignas(64) std::atomic<T> top_initial{ 0 };
				alignas(64) std::atomic<T> top_count{ 0 };
				alignas(64) std::atomic<T> top_generation{ 0 };

				alignas(64) std::atomic<int> no_registered{ 0 };
				alignas(64) std::atomic<bool> setup_done{ false };

				static thread_local int tl_group;

			public:
				explicit hierarchical_spin_barrier(int count, int max_groups_ = 256)
					: total_count(count), max_groups(max_groups_),
					groups(new group_state_t[max_groups_])
				{
				}

				// Call exactly once per participating thread, from that thread,
				// before its first arrive_and_wait(). Blocks until all `count`
				// threads have registered, so group sizes are fully known
				// before anyone starts waiting on them.
				void register_thread(int group)
				{
					tl_group = group;
					groups[group].initial.fetch_add(1, std::memory_order_relaxed);

					if (no_registered.fetch_add(1, std::memory_order_acq_rel) + 1 == total_count)
					{
						// last thread to register: finalize per-group and top-level counters
						T no_groups = 0;
						for (int g = 0; g < max_groups; ++g)
						{
							T gi = groups[g].initial.load(std::memory_order_relaxed);
							if (gi > 0)
							{
								groups[g].count.store(gi, std::memory_order_relaxed);
								++no_groups;
							}
						}
						top_initial.store(no_groups, std::memory_order_relaxed);
						top_count.store(no_groups, std::memory_order_relaxed);

						setup_done.store(true, std::memory_order_release);
					}
					else
					{
						while (!setup_done.load(std::memory_order_acquire))
							utils::noop();
					}
				}

				template <typename F>
				void arrive_and_wait(F&& on_completion)
				{
					auto& gs = groups[tl_group];

					T local_gen = gs.generation.load(std::memory_order_acquire);

					if (gs.count.fetch_sub(1, std::memory_order_acq_rel) == 1)
					{
						// last member of this group -> becomes its representative at the top level
						T top_gen = top_generation.load(std::memory_order_acquire);

						if (top_count.fetch_sub(1, std::memory_order_acq_rel) == 1)
						{
							on_completion();
							top_count.store(top_initial.load(std::memory_order_relaxed), std::memory_order_release);
							top_generation.fetch_add(1, std::memory_order_acq_rel);
						}
						else
						{
							while (top_generation.load(std::memory_order_acquire) == top_gen)
								utils::noop();
						}

						// release the rest of this group
						gs.count.store(gs.initial.load(std::memory_order_relaxed), std::memory_order_release);
						gs.generation.fetch_add(1, std::memory_order_acq_rel);
					}
					else
					{
						while (gs.generation.load(std::memory_order_acquire) == local_gen)
							utils::noop();
					}
				}

				void arrive_and_wait()
				{
					arrive_and_wait([] {});
				}
			};

			template <typename T>
			thread_local int hierarchical_spin_barrier<T>::tl_group = -1;
		}

		// *********************************************************************
		class active_thread_pool_state
		{
			template <unsigned MAX_POOL_SIZE_HARD_LIMIT>
			friend class active_thread_pool;

			std::atomic<std::size_t> no_working{};
			std::exception_ptr exception_ptr{};

			std::mutex mtx;

			void inc()
			{
				no_working.fetch_add(1);
			}

			void dec()
			{
//				no_working.fetch_sub(1);
				if (no_working.fetch_sub(1, std::memory_order_acq_rel) == 1)
					no_working.notify_all();
			}

			void set_exception(std::exception_ptr ptr)
			{
				std::lock_guard<std::mutex> lck(mtx);
				if (exception_ptr == nullptr)
					exception_ptr = ptr;
			}

		public:
			active_thread_pool_state() = default;

			void reserve(std::size_t n)
			{
				// Do nothing here
			}

			std::exception_ptr get_exception()
			{
				std::lock_guard<std::mutex> lck(mtx);
				return exception_ptr;
			}

			bool was_exception()
			{
				std::lock_guard<std::mutex> lck(mtx);
				return exception_ptr != nullptr;
			}

			void wait() noexcept
			{
				auto v = no_working.load(std::memory_order_acquire);
				while (v != 0)
				{
					no_working.wait(v, std::memory_order_acquire);
					v = no_working.load(std::memory_order_acquire);
				}
			}

			void heavy_wait() noexcept
			{
				//			while (is_operating.test())
				while (no_working.load() != 0) [[likely]]
					;
			}

			void busy_wait() noexcept
			{
				//			heavy_wait();
				//			return;

				//			while (is_operating.test())
//				while (no_working.load() != 0) [[likely]]
				while (no_working.load(std::memory_order_acquire) != 0) [[likely]]
					utils::noop();
			}

			bool is_ready()
			{
				return no_working.load() == 0;
				//			return !is_operating.test();
			}

			void clear_exception()
			{
				std::lock_guard<std::mutex> lck(mtx);
				exception_ptr = nullptr;
			}
		};


		// *********************************************************************
		template<unsigned MAX_POOL_SIZE_HARD_LIMIT = 256>
		class active_thread_pool
		{
		public:
			using pool_state_t = active_thread_pool_state;
			using thread_factory_t = std::function<std::thread(std::function<void()>)>;
				
		private:
			static const std::size_t NO_MASKS = (MAX_POOL_SIZE_HARD_LIMIT + 63) / 64;

			std::size_t busy_ticks;
			std::size_t max_pool_size;

			std::atomic<uint64_t> masks_waiting[NO_MASKS] = {};
			std::atomic<uint64_t> masks_sleeping[NO_MASKS] = {};

//			std::atomic<std::size_t> tot_launches{};
//			std::atomic<uint32_t> cur_rotation{};

			std::vector<std::thread> workers;
			thread_factory_t thread_factory;

			//		utils::spin_mutex mtx;

			static const uint64_t thread_state_sleeping = 0;
			static const uint64_t thread_state_waiting = 1;
			static const uint64_t thread_state_code_loading = 2;
			static const uint64_t thread_state_ready_for_start = 3;
			static const uint64_t thread_state_working = 4;
			static const uint64_t thread_state_terminating = 5;

#ifdef REFRESH_ATP_STATS
			std::atomic<uint64_t> n_sleeping_use{};
			std::atomic<uint64_t> n_waiting_use{};
			std::atomic<uint64_t> n_waiting_to_sleeping{};
#endif


			// *********************************************************************
			struct alignas(128) worker_state_t
			{
				std::atomic<uint64_t> local_state{};
	#if !defined(__wasm__) && !defined(ARCH_WASM)
			std::binary_semaphore local_sem{ 0 };
#endif
				pool_state_t* pool_ptr{ nullptr };
				std::function<void()> task{};

				/*#ifdef REFRESH_ATP_STATS
							std::atomic<uint64_t> loc_sleeping_use{};
							std::atomic<uint64_t> loc_waiting_use{};
							std::atomic<uint64_t> loc_waiting_to_sleeping{};
				#endif*/

			public:
				// *********************************************************************
				worker_state_t() {};
			};

			void worker_body(std::atomic<uint64_t>& mask_waiting, std::atomic<uint64_t>& mask_sleeping, worker_state_t& worker_state, uint64_t worker_id, std::size_t busy_ticks)
			{
				auto& my_state = worker_state.local_state;
#if !defined(__wasm__) && !defined(ARCH_WASM)
				auto& my_sem = worker_state.local_sem;
#endif

				uint64_t my_mask = 1ull << (worker_id % 64);

				while (true)
				{
					auto current_state = my_state.load();

					switch (current_state)
					{
					case thread_state_sleeping:
//						my_state.wait(thread_state_sleeping);
#if defined(__wasm__) || defined(ARCH_WASM)
						while (my_state.load() == thread_state_sleeping)
							std::this_thread::yield();
#else
						my_sem.acquire();
#endif
						break;
					case thread_state_terminating:
						return;
					case thread_state_waiting:
					{
						for (std::size_t i = 0; i < busy_ticks; ++i)
						{
							//						if (my_state.load(memory_order_relaxed) != thread_state_waiting)
							if (my_state.load() != thread_state_waiting) [[unlikely]]
								break;
							utils::noop();
						}

						{
							auto tmp = thread_state_waiting;
							my_state.compare_exchange_strong(tmp, thread_state_sleeping);
						}
						break;
					}
					case thread_state_code_loading:
					{
						auto tmp = thread_state_code_loading;
						my_state.compare_exchange_strong(tmp, thread_state_ready_for_start);

						//					while (my_state.load(memory_order_relaxed) != thread_state_working)
						while (my_state.load() != thread_state_working)
						{
							utils::noop();
						}
						//					break;
					}
					[[fallthrough]];
					case thread_state_working:
#ifdef REFRESH_ATP_TASK_CALL_PROFILE
					{
						high_resolution_clock::time_point t1, t2, t3, t4, t5;
						t1 = high_resolution_clock::now();
#endif
						try
						{
#ifdef REFRESH_ATP_TASK_CALL_PROFILE
							t2 = high_resolution_clock::now();
#endif
							worker_state.task();
#ifdef REFRESH_ATP_TASK_CALL_PROFILE
							t3 = high_resolution_clock::now();
#endif

							auto curr_pool_ptr = worker_state.pool_ptr;

							my_state.store(thread_state_waiting);
							mask_waiting.fetch_or(my_mask);

							if (curr_pool_ptr)
								curr_pool_ptr->dec();

#ifdef REFRESH_ATP_TASK_CALL_PROFILE
							t4 = high_resolution_clock::now();
#endif
						}
						catch (...)
						{
							if (worker_state.pool_ptr)
							{
//								std::cerr << "Exception: " + std::string(e.what()) + "\n";
//								fflush(stderr);

								auto curr_pool_ptr = worker_state.pool_ptr;

								my_state.store(thread_state_waiting);
								mask_waiting.fetch_or(my_mask);

								curr_pool_ptr->set_exception(std::current_exception());
								curr_pool_ptr->dec();

								continue;
							}
						}

#ifdef REFRESH_ATP_TASK_CALL_PROFILE
						t5 = high_resolution_clock::now();

						auto d1 = 1000000 * std::chrono::duration<double>(t2 - t1).count();
						auto d2 = 1000000 * std::chrono::duration<double>(t3 - t2).count();
						auto d3 = 1000000 * std::chrono::duration<double>(t4 - t3).count();
						auto d4 = 1000000 * std::chrono::duration<double>(t5 - t4).count();

						cout << to_string(d1) + "us  " + to_string(d2) + "us  " + to_string(d3) + "us  " + to_string(d4) + "us\n";
					}
#endif

					break;
					default:
//						exit(1);
						throw std::runtime_error("Invalid thread state");
					}
				}
			}

			std::array<worker_state_t, MAX_POOL_SIZE_HARD_LIMIT> worker_states;

			// *********************************************************************
			void empty_loop(std::size_t n)
			{
				volatile std::size_t aux = 0;

				for (std::size_t i = 0; i < n; ++i)
				{
					aux = aux + 1;
					utils::noop();
				}
			}

			// *********************************************************************
			void adjust_busy_time(const std::chrono::duration<double> busy_time)
			{
				std::chrono::duration<double> diff;

				busy_ticks = 8;

				while (busy_ticks < (1ull << 21))
				{
					auto t1 = std::chrono::high_resolution_clock::now();
					empty_loop(busy_ticks);
					auto t2 = std::chrono::high_resolution_clock::now();

					diff = t2 - t1;

					if (diff >= busy_time)
						break;

					if (busy_ticks & (busy_ticks - 1))
					{
						busy_ticks &= busy_ticks - 1;
						busy_ticks *= 2;
					}
					else
						busy_ticks += busy_ticks / 2;
				}

				if (diff.count() > 0)
					busy_ticks = size_t(busy_ticks * busy_time.count() / diff.count());
			}

			// *********************************************************************
			void init_workers(const std::size_t init_pool_size)
			{
				if(init_pool_size > max_pool_size)
					throw std::invalid_argument("Initial pool size cannot be greater than maximum pool size");

				workers.reserve(MAX_POOL_SIZE_HARD_LIMIT);
				workers.resize(max_pool_size);

				for (std::size_t i = 0; i < max_pool_size; ++i)
				{
					if (i < init_pool_size)
					{
						masks_waiting[i / 64].fetch_or(1ull << (i % 64));
						worker_states[i].local_state = thread_state_waiting;
					}
					else
					{
						masks_sleeping[i / 64].fetch_or(1ull << (i % 64));
						worker_states[i].local_state = thread_state_sleeping;
					}

					worker_states[i].pool_ptr = nullptr;
//					workers[i] = std::thread([&, i] {worker_body(masks_waiting[i / 64], masks_sleeping[i / 64], worker_states[i], i, busy_ticks); });
					workers[i] = thread_factory([&, i] {worker_body(masks_waiting[i / 64], masks_sleeping[i / 64], worker_states[i], i, busy_ticks); });
				}
			}

			// *********************************************************************
			int64_t find_free_worker(const std::function<void()>& fun)
			{
				int64_t worker_id = -1;

				// Try to find waiting worker with the same job type
				/*
				for (int i = 0; i < (max_pool_size + 63) / 64 && worker_id < 0; ++i)
				{
					uint64_t m = masks_waiting[i];
					uint64_t low_masker = ~0ull;

					while (m & low_masker)
					{
						int id = std::countr_zero(m & low_masker);

						uint64_t new_m = m & ~(1ull << id);

						if (masks_waiting[i].compare_exchange_strong(m, new_m)) [[likely]]
						{
							worker_id = i * 64 + id;

							if (strcmp(worker_states[worker_id].task.target_type().name(), fun.target_type().name()) != 0)
							{
								masks_waiting[i].fetch_or(1ull << id);
								worker_id = -1;

								if (id == 63)
									low_masker = 0;
								else
									low_masker = ~0ull << (id + 1);
								continue;
							}

							uint64_t tmp = thread_state_waiting;
							if (!worker_states[worker_id].local_state.compare_exchange_strong(tmp, thread_state_code_loading))
							{
								masks_sleeping[i].fetch_or(1ull << id);
								worker_id = -1;
								continue;
							}

							break;
						}
					}
				}

				if (worker_id >= 0)
					return worker_id;
				*/

				// Try to find any waiting worker
				for (int i = 0; i < int((max_pool_size + 63) / 64) && worker_id < 0; ++i)
				{
					uint64_t m = masks_waiting[i];

					while (m)
					{
						int id = std::countr_zero(m);

						uint64_t new_m = m & ~(1ull << id);

						if (masks_waiting[i].compare_exchange_strong(m, new_m)) [[likely]]
						{
							worker_id = i * 64 + id;

							uint64_t tmp = thread_state_waiting;
							if (worker_states[worker_id].local_state.compare_exchange_strong(tmp, thread_state_code_loading))
								break;
							masks_sleeping[i].fetch_or(1ull << id);
							worker_id = -1;
						}
					}
				}

				if (worker_id >= 0)
					return worker_id;

				// Try to find sleeping worker
				for (int i = 0; i < int((max_pool_size + 63) / 64) && worker_id < 0; ++i)
				{
					uint64_t m = masks_sleeping[i];

					while (m)
					{
						int id = std::countr_zero(m);
						uint64_t new_m = m & ~(1ull << id);

						if (masks_sleeping[i].compare_exchange_strong(m, new_m)) [[likely]]
						{
							worker_id = i * 64 + id;
							worker_states[worker_id].local_state.store(thread_state_code_loading);
							break;
						}
					}
				}

				return worker_id;
			}

			// *********************************************************************
			void assign_and_start(int64_t worker_id, std::function<void()>&& fun, active_thread_pool::pool_state_t* pool_state)
			{
				pool_state->inc();
				auto& worker_state = worker_states[worker_id];
				worker_state.pool_ptr = pool_state;

				worker_state.task = std::forward<std::function<void()>>(fun);
				//worker_state.task.swap(fun);

				bool need_to_notify = true;
				auto tmp_state = thread_state_ready_for_start;
				if (worker_state.local_state.compare_exchange_strong(tmp_state, thread_state_working))
					need_to_notify = false;
				else
					worker_state.local_state = thread_state_working;

				if (need_to_notify)
				{
//					worker_state.local_state.notify_one();
#if !defined(__wasm__) && !defined(ARCH_WASM)
					worker_state.local_sem.release();
#endif
				}
			}

		public:
			// *********************************************************************
			active_thread_pool(std::size_t init_pool_size, std::size_t max_pool_size, std::chrono::duration<double> busy_time = std::chrono::milliseconds(2),
				thread_factory_t factory = utils::default_thread_factory) :
				busy_ticks(0),
				max_pool_size(max_pool_size),
				thread_factory(std::move(factory))
			{
				if(max_pool_size > MAX_POOL_SIZE_HARD_LIMIT)
					throw std::invalid_argument("Maximum pool size cannot be greater than " + std::to_string(MAX_POOL_SIZE_HARD_LIMIT));

				adjust_busy_time(busy_time);

#ifdef REFRESH_ATP_DEBUG
				std::cout << "atp busy_ticks: " << busy_ticks << std::endl;
#endif

				init_workers(init_pool_size);
			}

			// *********************************************************************
			active_thread_pool(std::size_t init_pool_size, std::size_t max_pool_size, std::size_t busy_ticks,
				thread_factory_t factory = utils::default_thread_factory) :
				max_pool_size(max_pool_size),
				busy_ticks(busy_ticks),
				thread_factory(std::move(factory))
			{
#ifdef REFRESH_ATP_DEBUG
				std::cout << "atp busy_ticks: " << busy_ticks << std::endl;
#endif

				if (max_pool_size > MAX_POOL_SIZE_HARD_LIMIT)
					throw std::invalid_argument("Maximum pool size cannot be greater than " + std::to_string(MAX_POOL_SIZE_HARD_LIMIT));

				init_workers(init_pool_size);
			}

			active_thread_pool(const active_thread_pool&) = delete;
			active_thread_pool& operator=(const active_thread_pool&) = delete;

			// *********************************************************************
			~active_thread_pool()
			{
				//			std::cout << "No. ATP launches: " << tot_launches.load() << std::endl;

				try
				{
					cancel();
				}
				catch(...)
				{
					// Do nothing, we are terminating anyway
				}
			}

			// *********************************************************************
			bool is_active() const noexcept
			{
				return true;
			}

			// *********************************************************************
			void launch(std::function<void()>&& fun, active_thread_pool::pool_state_t* pool_state)
			{
#ifdef REFRESH_ATP_LAUNCH_PROFILE
				auto t1 = high_resolution_clock::now();
#endif

//				tot_launches++;

//				auto my_rotation = cur_rotation.fetch_add(1) & 63;

				int64_t worker_id = -1;

				while (true)
				{
					worker_id = find_free_worker(fun);

					if (worker_id >= 0)
						break;
				}

#ifdef REFRESH_ATP_LAUNCH_PROFILE
				auto t2 = high_resolution_clock::now();
#endif

				assign_and_start(worker_id, std::move(fun), pool_state);
			}

			// *********************************************************************
			bool try_launch(std::function<void()>&& fun, active_thread_pool::pool_state_t* pool_state)
			{
				int64_t worker_id = find_free_worker(fun);

				if(worker_id < 0)
					return false;

				assign_and_start(worker_id, std::move(fun), pool_state);

				return true;
			}

			// *********************************************************************
			void cancel() noexcept
			{
				//mtx.lock();

				if (workers.empty()) 
					return;

				// Set state to terminating for all workers
				for (std::size_t i = 0; i < max_pool_size; ++i)
				{
					worker_states[i].local_state.store(thread_state_terminating);
//					worker_states[i].local_state.notify_one();
#if !defined(__wasm__) && !defined(ARCH_WASM)
					worker_states[i].local_sem.release();
#endif

					/*#ifdef REFRESH_ATP_STATS
									n_waiting_to_sleeping += workers[i].loc_waiting_to_sleeping;
					#endif*/
				}

				for (auto& t : workers)
					t.join();
				workers.clear();

#ifdef REFRESH_ATP_STATS
				std::cerr << "No. waiting use        : " << n_waiting_use << std::endl;
				std::cerr << "No. sleeping use       : " << n_sleeping_use << std::endl;
				std::cerr << "No. waiting to sleeping: " << n_waiting_to_sleeping << std::endl;
#endif
			}

			// *********************************************************************
			std::size_t get_max_pool_size() const noexcept
			{
				return max_pool_size;
			}

			// *********************************************************************
			std::size_t get_no_free_workers() const
			{
				std::size_t count = 0;

				for (std::size_t i = 0; i < (max_pool_size + 63) / 64; ++i)
					count += std::popcount(masks_waiting[i].load() | masks_sleeping[i].load());

				return count > max_pool_size ? max_pool_size : count;
			}
		};


		// *********************************************************************
		//
		// *********************************************************************
		class async_pool_state
		{
			friend class async_pool;

			std::exception_ptr exception_ptr{};

			std::mutex mtx;

			std::vector<std::future<void>> workers;

			void add_future(std::future<void>&& fut)
			{
				std::lock_guard<std::mutex> lck(mtx);
				workers.emplace_back(std::move(fut));
			}

			void set_exception(std::exception_ptr ptr)
			{
				std::lock_guard<std::mutex> lck(mtx);
				if (exception_ptr == nullptr)
					exception_ptr = ptr;
			}

		public:
			async_pool_state() = default;

			void reserve(std::size_t n)
			{
				std::lock_guard<std::mutex> lck(mtx);
				workers.reserve(n);
			}

			std::exception_ptr get_exception()
			{
				std::lock_guard<std::mutex> lck(mtx);
				return exception_ptr;
			}

			bool was_exception()
			{
				std::lock_guard<std::mutex> lck(mtx);
				return exception_ptr != nullptr;
			}

			void wait()
			{
				std::lock_guard<std::mutex> lck(mtx);
				for (auto& f : workers)
				{
					try {
						f.wait();
					}
					catch (...)
					{
						if (exception_ptr == nullptr)
							exception_ptr = std::current_exception();
					}
				}

				workers.clear();
			}

			void heavy_wait()
			{
				wait();
			}

			void busy_wait()
			{
				wait();
			}

			bool is_ready()
			{
				std::lock_guard<std::mutex> lck(mtx);
				return workers.empty();
			}
		};

		// *********************************************************************
		class async_pool
		{
		public:
			using pool_state_t = async_pool_state;

		private:

		public:
			// *********************************************************************
			// Parameters just to give same interface at active_thread_pool
			async_pool(std::size_t init_pool_size = 0, std::size_t max_pool_size = 0, std::chrono::duration<double> busy_time = std::chrono::milliseconds(0))
			{
			}

			// *********************************************************************
			~async_pool()
			{
			}

			// *********************************************************************
			bool is_active()	const
			{
				return true;
			}

			// *********************************************************************
			void launch(std::function<void()>&& fun, async_pool::pool_state_t* pool_state)
			{
				pool_state->add_future(std::async(std::launch::async, fun));
			}

			// *********************************************************************
			void cancel()
			{
				// Do nothing
			}
		};
	}
}
