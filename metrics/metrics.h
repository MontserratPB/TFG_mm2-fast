#ifndef METRICS_H
#define METRICS_H

#include <pthread.h>
#include <stdlib.h>
#include <stdbool.h>

// minimizers information for metrics
typedef struct {
	__uint64_t key;
    __uint64_t lookup_accesses;
    __uint64_t range_adjustments;
} mm_metrics;

// Get the number of threads
extern int max_num_threads;

// Global arrays for metrics
extern bool* accessed;   // Array to store if a thread has accessed the index

extern int* num_index_accesses; // Array to store the number of accesses to the index per thread
extern int* num_total_index_accesses; // Array to store the total number of accesses to the index (final accesses + range adjustment accesses) per thread

extern int* accesses_w0_range_adjustments; // Array to store the number of accesses to the index without range adjustments per thread
extern int* accesses_w1_range_adjustment; // Array to store the number of accesses to the index with 1 range adjustment per thread
extern int* accesses_w2_range_adjustments; // Array to store the number of accesses to the index with 2 range adjustments per thread
extern int* accesses_w3_range_adjustments; // Array to store the number of accesses to the index with 3 range adjustments per thread
extern int* accesses_w4_range_adjustments; // Array to store the number of accesses to the index with 4 range adjustments per thread
extern int* accesses_w5_range_adjustments; // Array to store the number of accesses to the index with 5 range adjustments per thread
extern int* accesses_w6_range_adjustments; // Array to store the number of accesses to the index with 6 range adjustments per thread
extern int* accesses_w7_range_adjustments; // Array to store the number of accesses to the index with 7 range adjustments per thread
extern int* accesses_w8_range_adjustments; // Array to store the number of accesses to the index with 8 range adjustments per thread
extern int* accesses_wmore8_range_adjustments; // Array to store the number of accesses to the index with more than 8 range adjustments per thread

extern int* num_exact_matches; // Array to store the number of exact matches per thread
extern int* num_mm_matched; // Array to store the number of queries matched per thread
extern int* total_num_mm; // Array to store the total number of minimizers per thread
extern __uint64_t* exec_real_time_seeding; // Array to store the execution time of the seeding per thread
extern __uint64_t* exec_real_time_lookup; // Array to store the execution time of the seeds lookup per thread

// Perf metrics
extern int num_counters;
extern int group_counters;

extern __uint64_t* cycles;
extern __uint64_t* instructions;
extern __uint64_t* all_loads;
extern __uint64_t* all_stores;
extern __uint64_t* llc_references;
extern __uint64_t* llc_misses;
extern __uint64_t* cache_references;
extern __uint64_t* cache_misses;
extern __uint64_t* branch_instructions;
extern __uint64_t* branch_misses;
extern __uint64_t* retired_branch_instructions;
extern __uint64_t* mispredicted_branch_instructions;
extern __uint64_t* stlb_miss_loads;
extern __uint64_t* stlb_miss_stores;

// Topdown metrics
typedef struct {
    __uint64_t cycles;
    __uint64_t instructions;
    __uint64_t cache_misses;
    __uint64_t slots;
    __uint64_t uops_retired;
    __uint64_t backend_slots;
    __uint64_t bad_spec_slots;
    __uint64_t memory_slots;
} TopdownCounters;
extern TopdownCounters* td_counters;

typedef struct {
    double backend_bound;
    double bad_spec;
    double retiring;
    double memory_bound;
    double frontend_bound;
    double core_bound;
} TopdownMetrics;

void set_metrics_values(int num_threads, int n_counters);

#endif // METRICS_H