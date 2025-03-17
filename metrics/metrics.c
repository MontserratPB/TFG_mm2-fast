// metrics.c
#include "metrics.h"
#include <stdbool.h>

// Get the number of threads
int max_num_threads;

bool* accessed;

int* num_index_accesses; 
int* num_total_index_accesses; 

int* accesses_w0_range_adjustments; 
int* accesses_w1_range_adjustment; 
int* accesses_w2_range_adjustments; 
int* accesses_w3_range_adjustments;
int* accesses_w4_range_adjustments; 
int* accesses_w5_range_adjustments;
int* accesses_w6_range_adjustments;
int* accesses_w7_range_adjustments;
int* accesses_w8_range_adjustments; 
int* accesses_wmore8_range_adjustments;

int* num_exact_matches; 
int* num_mm_matched; 
int* total_num_mm; 
double* exec_real_time_seeding; 
double* exec_real_time_lookup;

void set_num_threads(int num_threads){
    max_num_threads = num_threads;
    accessed = (bool*)malloc(max_num_threads * sizeof(bool));
    num_index_accesses = (int*)malloc(max_num_threads * sizeof(int));
    num_total_index_accesses = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w0_range_adjustments = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w1_range_adjustment = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w2_range_adjustments = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w3_range_adjustments = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w4_range_adjustments = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w5_range_adjustments = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w6_range_adjustments = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w7_range_adjustments = (int*)malloc(max_num_threads * sizeof(int));
    accesses_w8_range_adjustments = (int*)malloc(max_num_threads * sizeof(int));
    accesses_wmore8_range_adjustments = (int*)malloc(max_num_threads * sizeof(int));
    num_exact_matches = (int*)malloc(max_num_threads * sizeof(int));
    num_mm_matched = (int*)malloc(max_num_threads * sizeof(int));
    total_num_mm = (int*)malloc(max_num_threads * sizeof(int));
    exec_real_time_seeding = (double*)malloc(max_num_threads * sizeof(double));
    exec_real_time_lookup = (double*)malloc(max_num_threads * sizeof(double));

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
    }
}