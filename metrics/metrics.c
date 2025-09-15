// metrics.c
#include "metrics.h"
#include <stdbool.h>
#include <stdint.h>


// Get the number of threads
int max_num_threads;

bool* accessed;

uint64_t* num_index_accesses; 
uint64_t* num_total_index_accesses; 

uint64_t* accesses_w0_range_adjustments; 
uint64_t* accesses_w1_range_adjustment; 
uint64_t* accesses_w2_range_adjustments; 
uint64_t* accesses_w3_range_adjustments;
uint64_t* accesses_w4_range_adjustments; 
uint64_t* accesses_w5_range_adjustments;
uint64_t* accesses_w6_range_adjustments;
uint64_t* accesses_w7_range_adjustments;
uint64_t* accesses_w8_range_adjustments; 
uint64_t* accesses_wmore8_range_adjustments;

uint64_t* num_exact_matches; 
uint64_t* num_mm_matched; 
uint64_t* total_num_mm; 
uint64_t* exec_real_time_seeding; 
uint64_t* exec_real_time_lookup;

// Perf metrics
int num_counters; // The number of counters in the group
int group_counters = -1; // The group of counters that we want to analyze
uint64_t* cycles;
uint64_t* instructions;
uint64_t* all_loads;
uint64_t* all_stores;
uint64_t* llc_references;
uint64_t* llc_misses;
uint64_t* cache_references;
uint64_t* cache_misses;
uint64_t* branch_instructions;
uint64_t* branch_misses;
uint64_t* retired_branch_instructions;
uint64_t* mispredicted_branch_instructions;
uint64_t* stlb_miss_loads;
uint64_t* stlb_miss_stores;

// Topdown metrics
TopdownCounters* td_counters;

void set_metrics_values(int num_threads, int n_counters){
    max_num_threads = num_threads;
    num_counters = n_counters;
    accessed = (bool*)malloc(max_num_threads * sizeof(bool));
    num_index_accesses = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    num_total_index_accesses = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w0_range_adjustments = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w1_range_adjustment = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w2_range_adjustments = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w3_range_adjustments = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w4_range_adjustments = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w5_range_adjustments = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w6_range_adjustments = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w7_range_adjustments = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_w8_range_adjustments = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    accesses_wmore8_range_adjustments = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    num_exact_matches = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    num_mm_matched = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    total_num_mm = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    exec_real_time_seeding = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    exec_real_time_lookup = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    cycles = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    instructions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    all_loads = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    all_stores = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    llc_references = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    llc_misses = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    cache_references = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    cache_misses = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    branch_instructions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    branch_misses = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    retired_branch_instructions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    mispredicted_branch_instructions = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    stlb_miss_loads = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));
    stlb_miss_stores = (uint64_t*)malloc(max_num_threads * sizeof(uint64_t));

    // Initialize the topdown metrics arrays
    td_counters = (TopdownCounters*)malloc(max_num_threads * sizeof(TopdownCounters));

    // Initialize all arrays to zero
    for (int i = 0; i < max_num_threads; i++) {
        num_index_accesses[i] = 0;
        num_total_index_accesses[i] = 0;
        accesses_w0_range_adjustments[i] = 0;
        accesses_w1_range_adjustment[i] = 0;
        accesses_w2_range_adjustments[i] = 0;
        accesses_w3_range_adjustments[i] = 0;
        accesses_w4_range_adjustments[i] = 0;
        accesses_w5_range_adjustments[i] = 0;
        accesses_w6_range_adjustments[i] = 0;
        accesses_w7_range_adjustments[i] = 0;
        accesses_w8_range_adjustments[i] = 0;
        accesses_wmore8_range_adjustments[i] = 0;
        num_exact_matches[i] = 0;
        num_mm_matched[i] = 0;
        total_num_mm[i] = 0;
        exec_real_time_seeding[i] = 0;
        exec_real_time_lookup[i] = 0;
        accessed[i] = false;
        cycles[i] = 0;
        instructions[i] = 0;
        all_loads[i] = 0;
        all_stores[i] = 0;
        llc_references[i] = 0;
        llc_misses[i] = 0;
        cache_references[i] = 0;
        cache_misses[i] = 0;
        branch_instructions[i] = 0;
        branch_misses[i] = 0;
        retired_branch_instructions[i] = 0;
        mispredicted_branch_instructions[i] = 0;
        stlb_miss_loads[i] = 0;
        stlb_miss_stores[i] = 0;

        td_counters[i].cycles = 0;
        td_counters[i].instructions = 0;
        td_counters[i].cache_misses = 0;
        td_counters[i].slots = 0;
        td_counters[i].uops_retired = 0;
        td_counters[i].backend_slots = 0;
        td_counters[i].bad_spec_slots = 0;
        td_counters[i].memory_slots = 0;
    }
}