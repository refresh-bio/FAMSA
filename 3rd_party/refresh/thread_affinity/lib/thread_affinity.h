#pragma once

#define NOMINMAX
#include <hwloc.h>
#include <vector>
#include <iostream>
#include <string>
#include <sstream>
#include <mutex>
#include <map>
#include <set>
#include <algorithm>
#include <functional> 
#include <thread>
#include <atomic>

// Uncomment the following line to enable timing measurements
// #define REFRESH_AFFINITY_TIMINGS

#ifdef REFRESH_AFFINITY_TIMINGS
#include <chrono>
#endif

namespace refresh
{
    class cpu_topology 
    {
        struct cache_info 
        {
            int level;
            size_t size;
            unsigned linesize;
            int associativity;
            std::string type;
        };

    public:
        struct core_data 
        {
            int logical_id;
            std::vector<int> pu_os_indices;
            bool is_efficiency_core;
            int efficiency_ranking;
            std::vector<cache_info> private_caches;
        };

        struct ccd_info 
        {
            int l3_index;
            size_t l3_size;
            int numa_node;
            hwloc_cpuset_t cpuset;
            std::vector<core_data> cores;
        };

    private:
        hwloc_topology_t topology;
        std::vector<ccd_info> ccds;
        int total_cores = 0;
        int total_pu = 0;
        double parsing_time = 0.0;

        cpu_topology() 
        {
#ifdef REFRESH_AFFINITY_TIMINGS
            auto start = std::chrono::high_resolution_clock::now();
#endif
#ifdef _WIN32
            _putenv("HWLOC_COMPONENTS_VERBOSE=0");
#else
            setenv("HWLOC_COMPONENTS_VERBOSE", "0", 1);
#endif
            hwloc_topology_init(&topology);
            hwloc_topology_load(topology);

			// Restrict to the current process's CPU binding if it is set
            hwloc_cpuset_t bound = hwloc_bitmap_alloc();
            if (hwloc_get_cpubind(topology, bound, HWLOC_CPUBIND_PROCESS) == 0 && !hwloc_bitmap_iszero(bound))
                hwloc_topology_restrict(topology, bound, HWLOC_RESTRICT_FLAG_REMOVE_CPULESS);
            hwloc_bitmap_free(bound);

            total_cores = hwloc_get_nbobjs_by_type(topology, HWLOC_OBJ_CORE);
            total_pu = hwloc_get_nbobjs_by_type(topology, HWLOC_OBJ_PU);
            parse_topology();

#ifdef REFRESH_AFFINITY_TIMINGS
            auto end = std::chrono::high_resolution_clock::now();
            parsing_time = std::chrono::duration<double, std::milli>(end - start).count();
#endif
        }

        void parse_topology() 
        {
            int nr_kinds = hwloc_cpukinds_get_info(topology, 0, nullptr, nullptr, nullptr, nullptr, 0);
            struct cpu_kind_data { hwloc_cpuset_t cpuset; int efficiency; };
            std::vector<cpu_kind_data> kinds;
        
            for (int k = 0; k < nr_kinds; k++) 
            {
                hwloc_cpuset_t ks = hwloc_bitmap_alloc();
                int eff;

                if (hwloc_cpukinds_get_info(topology, k, ks, &eff, nullptr, nullptr, 0) == 0) 
                    kinds.push_back({ ks, eff });
                else 
                    hwloc_bitmap_free(ks); 
            }

            int l3_count = hwloc_get_nbobjs_by_type(topology, HWLOC_OBJ_L3CACHE);
            hwloc_obj_type_t domain_type = (l3_count > 0) ? HWLOC_OBJ_L3CACHE : HWLOC_OBJ_L2CACHE;
            int domain_count = hwloc_get_nbobjs_by_type(topology, domain_type);

            for (int i = 0; i < domain_count; ++i) {

                hwloc_obj_t domain_obj = hwloc_get_obj_by_type(topology, domain_type, i);
                ccd_info info;
                info.l3_index = i;
                info.l3_size = (domain_obj->attr) ? domain_obj->attr->cache.size : 0;
                // hwloc_get_ancestor_obj_by_type(..., HWLOC_OBJ_NUMANODE, ...) only walks
                // *normal* tree ancestors. Since hwloc 2.x, NUMA nodes are commonly attached
                // to the topology as memory children (a separate parent/child relationship)
                // rather than being a literal normal-tree ancestor of cache objects, so on
                // some real topologies (confirmed on an AMD EPYC box with per-CCD L3 domains)
                // that ancestor search silently returns null for every domain, even though the
                // machine genuinely has several NUMA nodes. domain_obj->nodeset is hwloc's own
                // recommended way to ask "which NUMA node(s) are close to this object" - it
                // doesn't depend on tree shape, and its bit positions are OS NUMA node indices
                // directly (see hwloc_get_numanode_obj_by_os_index()'s doc comment).
                info.numa_node = (domain_obj->nodeset && !hwloc_bitmap_iszero(domain_obj->nodeset))
                    ? hwloc_bitmap_first(domain_obj->nodeset) : -1;
                info.cpuset = hwloc_bitmap_dup(domain_obj->cpuset);
                hwloc_obj_t core = nullptr;
                
                while ((core = hwloc_get_next_obj_inside_cpuset_by_type(topology, domain_obj->cpuset, HWLOC_OBJ_CORE, core))) 
                {
                    core_data cdata;
                    cdata.logical_id = core->logical_index;
                    cdata.is_efficiency_core = false;
                    cdata.efficiency_ranking = 0;
                    for (const auto& kind : kinds) 
                    {
                        if (hwloc_bitmap_intersects(kind.cpuset, core->cpuset)) 
                        {
                            cdata.efficiency_ranking = kind.efficiency;
                            if (nr_kinds > 1 && kind.efficiency == 0) 
                                cdata.is_efficiency_core = true;
                            break;
                        }
                    }
                    hwloc_obj_t parent = core->parent;
                    while (parent && parent != domain_obj) 
                    {
                        if (hwloc_obj_type_is_cache(parent->type)) 
                        {
                            cache_info ci;
                            ci.level = parent->attr->cache.depth;
                            ci.size = parent->attr->cache.size;
                            ci.linesize = parent->attr->cache.linesize;
                            ci.associativity = parent->attr->cache.associativity;
                            auto type = parent->attr->cache.type;
                            if (type == HWLOC_OBJ_CACHE_INSTRUCTION) ci.type = "Instruction";
                            else if (type == HWLOC_OBJ_CACHE_DATA) ci.type = "Data";
                            else ci.type = "Unified";
                            cdata.private_caches.push_back(ci);
                        }
                        
                        parent = parent->parent;
                    }
                    
                    hwloc_obj_t pu = nullptr;
                    while ((pu = hwloc_get_next_obj_inside_cpuset_by_type(topology, core->cpuset, HWLOC_OBJ_PU, pu))) 
                        cdata.pu_os_indices.push_back(pu->os_index);

                    info.cores.push_back(cdata);
                }

                ccds.push_back(info);
            }

            for (auto& k : kinds) 
                hwloc_bitmap_free(k.cpuset);

            std::sort(ccds.begin(), ccds.end(), [](const ccd_info& a, const ccd_info& b) {
                auto min_pu = [](const ccd_info& c) {
                    int m = 0x7fffffff;
                    for (auto& core : c.cores)
                        for (int p : core.pu_os_indices)
                            if (p < m)
                                m = p;
                    return m;
                    };
                return min_pu(a) < min_pu(b);
                });

            for (size_t i = 0; i < ccds.size(); ++i)
                ccds[i].l3_index = static_cast<int>(i);
        }

    public:
        cpu_topology(const cpu_topology&) = delete;
        cpu_topology& operator=(const cpu_topology&) = delete;
        
        ~cpu_topology() 
        {
            for (auto& ccd : ccds) 
                if (ccd.cpuset) 
                    hwloc_bitmap_free(ccd.cpuset);
            
            hwloc_topology_destroy(topology);
        }

        static cpu_topology& get_instance() 
        { 
            static cpu_topology instance; 
            return instance; 
        }        

        std::string get_summary_string() const 
        {
            std::stringstream ss;
            ss << "====================================================\n"
                << " HARDWARE TOPOLOGY REPORT\n"
                << "====================================================\n"
                << "Physical Cores:  " << total_cores << "\n"
                << "Logical Threads: " << total_pu << "\n"
                << "Domains (L3):    " << ccds.size() << "\n"
                << "Parsing Time:    " << parsing_time << " ms\n\n";
        
            for (const auto& ccd : ccds) 
            {
                ss << ">>> [ Domain #" << ccd.l3_index << " | L3 Size: " << ccd.l3_size / 1024 << " KB ]\n";
                ss << "    NUMA Node: " << (ccd.numa_node != -1 ? std::to_string(ccd.numa_node) : "UMA") << "\n";
                for (const auto& core : ccd.cores) 
                {
                    ss << "    + Core L#" << core.logical_id << (core.is_efficiency_core ? " [E-CORE]" : " [P-CORE]") << " -> PUs: [ ";
                    for (int p : core.pu_os_indices) ss << "OS#" << p << " ";
                    ss << "]\n";
                
                    for (const auto& cache : core.private_caches) 
                    {
                        ss << "      - L" << cache.level << " " << cache.type << ": " << cache.size / 1024 << " KB, "
                            << (cache.associativity == -1 ? "Fully Assoc" : std::to_string(cache.associativity) + "-way") << "\n";
                    }
                }
                
                ss << "\n";
            }
            
            ss << "====================================================\n";
            
            return ss.str();
        }

        hwloc_topology_t get_raw_topology() const { return topology; }
        const std::vector<ccd_info>& get_ccds() const { return ccds; }
    };

	// *****************************************************************************************
    //
	// *****************************************************************************************
    class thread_affinity_group
    {
    public:
        enum class debug_level { none = 0, basic = 1, verbose = 2 };
        enum class core_preference { prefer_performance, prefer_efficiency, any };
        // pack_cache_locality: keep threads of the group packed into as few L3 domains as possible (maximize cache sharing)
        // spread_bandwidth: distribute threads of the group evenly across L3 domains (maximize aggregate memory bandwidth / L3 capacity)
        enum class distribution_policy { pack_cache_locality, spread_bandwidth };

    private:
        debug_level log_level;
        core_preference preference;
        distribution_policy policy;
		std::atomic<uint32_t> no_pinned_succesfull = 0;
        std::atomic<uint32_t> no_pinned_failed = 0;

        // Shared tracker to coordinate PU usage across different affinity groups
        struct occupancy_tracker { std::map<int, int> pu_usage_count; std::mutex mtx; };
        static occupancy_tracker& get_tracker() { static occupancy_tracker t; return t; }

        std::map<std::thread::id, int> thread_assignments;
        std::mutex group_mtx;

        // Track which L3 domains this group has already "claimed"
        struct group_distribution { std::set<int> active_l3_indices; int next_rr_domain = 0; } current_dist;

#ifdef REFRESH_AFFINITY_TIMINGS
        std::atomic<double> pin_time{ 0.0 };
        std::atomic<size_t> pin_count{ 0 };
#endif

        void log(debug_level level, const std::string& msg) const
        {
            if (static_cast<int>(log_level) >= static_cast<int>(level))
                std::cerr << "[thread_affinity_group] " << msg << std::endl;
        }

        void apply_hw_affinity(int target_pu)
        {
            auto& t = cpu_topology::get_instance();
            hwloc_cpuset_t cpuset = hwloc_bitmap_alloc();

            if (target_pu != -1)
                hwloc_bitmap_set(cpuset, target_pu);
            else // Reset affinity to all available PUs
                hwloc_bitmap_copy(cpuset, hwloc_topology_get_complete_cpuset(t.get_raw_topology()));

            hwloc_set_cpubind(t.get_raw_topology(), cpuset, HWLOC_CPUBIND_THREAD);
            hwloc_bitmap_free(cpuset);
        }

    public:
        explicit thread_affinity_group(core_preference pref = core_preference::prefer_performance, debug_level debug = debug_level::none,
            distribution_policy dist = distribution_policy::pack_cache_locality) :
            log_level(debug), preference(pref), policy(dist)
        {
        }

        ~thread_affinity_group() {
#ifdef REFRESH_AFFINITY_TIMINGS
            if (pin_count > 0)
                log(debug_level::basic, "Avg pin operation time: " + std::to_string(pin_time.load() / pin_count.load()) + " ms");
#endif
        }

        // Factory method to create a thread that automatically pins/unpins itself
        template <typename Function, typename... Args>
        std::thread new_thread(Function&& f, Args&&... args)
        {
            return std::thread([this, f = std::forward<Function>(f)](auto&&... thread_args) mutable
                {
                    if (this->bind_current_thread())
                    {
						++no_pinned_succesfull;
                        std::invoke(std::move(f), std::forward<decltype(thread_args)>(thread_args)...);
                        this->unpin();
                    }
                    else
                    {
						++no_pinned_failed;
                        std::invoke(std::move(f), std::forward<decltype(thread_args)>(thread_args)...);
                    }
                }, std::forward<Args>(args)...);
        }

        bool bind_current_thread()
        {
            {
                std::lock_guard<std::mutex> lock(group_mtx);
                thread_assignments[std::this_thread::get_id()] = -1;
            }
            return pin();
        }

        void unbind_current_thread()
        {
            unpin();
        }

        bool pin()
        {
#ifdef REFRESH_AFFINITY_TIMINGS
            auto start = std::chrono::high_resolution_clock::now();
#endif
            auto& topo = cpu_topology::get_instance();
            auto& tracker = get_tracker();
            std::thread::id tid = std::this_thread::get_id();

            std::lock_guard<std::mutex> lock_t(tracker.mtx);
            std::lock_guard<std::mutex> lock_g(group_mtx);

            // Avoid double pinning
            if (thread_assignments.find(tid) == thread_assignments.end() || thread_assignments[tid] != -1)
                return true;

            int pu = find_best_pu_internal(topo, tracker);

            if (pu != -1) {
                tracker.pu_usage_count[pu]++;
                thread_assignments[tid] = pu;
                apply_hw_affinity(pu);

                // Determine core type for logging
                std::string type_str = "P-Core";
                for (auto& ccd : topo.get_ccds())
                    for (auto& core : ccd.cores)
                        if (std::find(core.pu_os_indices.begin(), core.pu_os_indices.end(), pu) != core.pu_os_indices.end())
                            if (core.is_efficiency_core) type_str = "E-Core";

                log(debug_level::basic, "Pinned thread to " + type_str + " (OS#" + std::to_string(pu) + ")");

#ifdef REFRESH_AFFINITY_TIMINGS
                pin_time += std::chrono::duration<double, std::milli>(std::chrono::high_resolution_clock::now() - start).count();
                pin_count++;
#endif
                return true;
            }

            log(debug_level::basic, "Pin FAILED - no free PU found for this thread (tracker shows all reachable PUs occupied)");
            return false;
        }

        void unpin()
        {
            auto& tracker = get_tracker();
            std::lock_guard<std::mutex> lock_t(tracker.mtx);
            std::lock_guard<std::mutex> lock_g(group_mtx);
            auto tid = std::this_thread::get_id();
            auto it = thread_assignments.find(tid);

            if (it != thread_assignments.end() && it->second != -1)
            {
                log(debug_level::verbose, "Unpinning thread from OS#" + std::to_string(it->second));
                tracker.pu_usage_count[it->second]--;
                it->second = -1;
                apply_hw_affinity(-1);
            }
        }

        // Returns the OS PU index the calling thread is currently pinned to (as decided by
        // pin()/bind_current_thread() for this group), or -1 if this thread isn't pinned by
        // this group (never pinned, pin() failed, or already unpinned). Meant to be called by
        // the pinned thread itself (e.g. from inside the function passed to new_thread()) to
        // learn its own assignment - this is bookkeeping already known to the group, so it's a
        // simple lookup rather than an OS query (no sched_getcpu()/GetCurrentProcessorNumber()
        // needed, and it works identically on every platform this class supports).
        int get_current_pu()
        {
            std::lock_guard<std::mutex> lock(group_mtx);
            auto it = thread_assignments.find(std::this_thread::get_id());
            return (it != thread_assignments.end()) ? it->second : -1;
        }

        static std::string dump_occupancy()
        {
            auto& tracker = get_tracker();
            std::lock_guard<std::mutex> lock(tracker.mtx);
            std::stringstream ss;
            for (auto& [pu, count] : tracker.pu_usage_count)
                if (count > 0)
                    ss << "OS#" << pu << ": " << count << " watek(i)\n";
            return ss.str();
        }

        void get_pin_statistics(uint32_t& success_count, uint32_t& failure_count) const
        {
            success_count = no_pinned_succesfull.load();
            failure_count = no_pinned_failed.load();
		}

    private:
        int find_best_pu_internal(cpu_topology& topo, occupancy_tracker& tracker)
        {
            const auto& ccds = topo.get_ccds();

            if (policy == distribution_policy::spread_bandwidth)
            {
                // Strict round-robin over L3 domains in index order, so every domain
                // (including the very first ones) gets used exactly once before any
                // domain is reused. This guarantees an even spread of threads across
                // all available L3 caches / memory controllers, unlike a "least
                // occupied" heuristic which can systematically skip some domains
                // (e.g. due to L3-size tie-breaking).
                int n_domains = (int)ccds.size();
                int pu = -1;
                int chosen_domain = -1;

                for (int attempt = 0; attempt < n_domains; ++attempt)
                {
                    int domain = (current_dist.next_rr_domain + attempt) % n_domains;
                    pu = find_pu_in_ccd(ccds[domain], tracker, true, true);
                    if (pu == -1)
                        pu = find_pu_in_ccd(ccds[domain], tracker, true, false);
                    if (pu != -1)
                    {
                        chosen_domain = domain;
                        break;
                    }
                }

                if (pu == -1)
                {
                    for (int attempt = 0; attempt < n_domains; ++attempt)
                    {
                        int domain = (current_dist.next_rr_domain + attempt) % n_domains;
                        pu = find_pu_in_ccd(ccds[domain], tracker, false, false);
                        if (pu != -1)
                        {
                            chosen_domain = domain;
                            break;
                        }
                    }
                }

                if (pu == -1)
                    pu = search_everywhere(ccds, tracker, false, false);

                if (chosen_domain != -1)
                    current_dist.next_rr_domain = (chosen_domain + 1) % n_domains;
                else
                    current_dist.next_rr_domain = (current_dist.next_rr_domain + 1) % n_domains;

                return (pu != -1) ? finalize_pin(pu, topo) : -1;
            }

            // Pick the best starting domain if none are active for this group
            if (current_dist.active_l3_indices.empty())
            {
                current_dist.active_l3_indices.insert(find_least_occupied_domain(ccds, tracker));
            }

            // --- SEARCH HIERARCHY ---

            // 1. Try to stay within already used L3 domains (Max Cache Locality)
            int pu = search_in_group_domains(ccds, tracker, true, true);

            // 2. Expand to other L3 domains within the same NUMA node (Memory Locality)
            if (pu == -1)
                pu = search_in_group_numa(ccds, tracker, true, true);

            // 3. Search everywhere for an empty physical core with P/E preference
            if (pu == -1)
                pu = search_everywhere(ccds, tracker, true, true);

            // 4. Search everywhere for an empty physical core (Ignore P/E preference)
            if (pu == -1)
                pu = search_everywhere(ccds, tracker, true, false);

            // 5. Last resort: Any available PU (allow SMT/Hyper-threading overlap)
            if (pu == -1)
                pu = search_everywhere(ccds, tracker, false, false);

            return (pu != -1) ? finalize_pin(pu, topo) : -1;
        }

        // Searches for cores within NUMA nodes already touched by this group
        int search_in_group_numa(const std::vector<cpu_topology::ccd_info>& ccds, occupancy_tracker& tracker, bool physical, bool pref)
        {
            std::set<int> active_numa_nodes;
            for (int l3_idx : current_dist.active_l3_indices)
                active_numa_nodes.insert(ccds[l3_idx].numa_node);

            for (int node_id : active_numa_nodes)
            {
                for (const auto& ccd : ccds)
                {
                    // Process only domains in our NUMA node not yet checked in Step 1
                    if (ccd.numa_node == node_id && current_dist.active_l3_indices.find(ccd.l3_index) == current_dist.active_l3_indices.end())
                    {
                        int pu = find_pu_in_ccd(ccd, tracker, physical, pref);
                        if (pu != -1) return pu;
                    }
                }
            }
            return -1;
        }

        int search_in_group_domains(const std::vector<cpu_topology::ccd_info>& ccds, occupancy_tracker& tracker, bool physical, bool pref)
        {
            for (int idx : current_dist.active_l3_indices)
            {
                int pu = find_pu_in_ccd(ccds[idx], tracker, physical, pref);
                if (pu != -1) return pu;
            }
            return -1;
        }

        int search_everywhere(const std::vector<cpu_topology::ccd_info>& ccds, occupancy_tracker& tracker, bool physical, bool pref)
        {
            for (const auto& ccd : ccds)
            {
                int pu = find_pu_in_ccd(ccd, tracker, physical, pref);
                if (pu != -1) return pu;
            }
            return -1;
        }

        int find_pu_in_ccd(const cpu_topology::ccd_info& ccd, occupancy_tracker& tracker, bool physical, bool pref)
        {
            for (const auto& core : ccd.cores)
            {
                if (pref)
                {
                    if (preference == core_preference::prefer_performance && core.is_efficiency_core) continue;
                    if (preference == core_preference::prefer_efficiency && !core.is_efficiency_core) continue;
                }

                int usage = 0;
                for (int p : core.pu_os_indices) usage += tracker.pu_usage_count[p];

                // Prefer entirely free physical cores
                if (physical && usage == 0) return core.pu_os_indices[0];

                // If physical core is not required, find any free logical PU
                if (!physical)
                    for (int p : core.pu_os_indices)
                        if (tracker.pu_usage_count[p] == 0) return p;
            }
            return -1;
        }

        int find_least_occupied_domain(const std::vector<cpu_topology::ccd_info>& ccds, occupancy_tracker& tracker)
        {
            int best_idx = 0;
            size_t min_occupancy = (size_t)-1;
            size_t max_l3_at_min = 0;

            for (int i = 0; i < (int)ccds.size(); ++i)
            {
                size_t current_occupancy = 0;
                for (const auto& core : ccds[i].cores)
                    for (int p : core.pu_os_indices)
                        current_occupancy += tracker.pu_usage_count[p];

                // Tie-breaker: If occupancy is equal, prefer the one with larger L3
                if (current_occupancy < min_occupancy)
                {
                    min_occupancy = current_occupancy;
                    max_l3_at_min = ccds[i].l3_size;
                    best_idx = i;
                }
                else if (current_occupancy == min_occupancy)
                {
                    if (ccds[i].l3_size > max_l3_at_min)
                    {
                        max_l3_at_min = ccds[i].l3_size;
                        best_idx = i;
                    }
                }
            }
            return best_idx;
        }

        int finalize_pin(int pu, const cpu_topology& topo)
        {
            for (auto& ccd : topo.get_ccds())
            {
                for (auto& core : ccd.cores)
                {
                    if (std::find(core.pu_os_indices.begin(), core.pu_os_indices.end(), pu) != core.pu_os_indices.end())
                    {
                        current_dist.active_l3_indices.insert(ccd.l3_index);
                        return pu;
                    }
                }
            }
            return pu;
        }
    }; 
}

#ifdef REFRESH_AFFINITY_TIMINGS
#undef REFRESH_AFFINITY_TIMINGS
#endif
