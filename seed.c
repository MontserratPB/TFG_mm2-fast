
/* The MIT License

Copyright (c) 2018-     Dana-Farber Cancer Institute
              2017-2018 Broad Institute, Inc.

Permission is hereby granted, free of charge, to any person obtaining
a copy of this software and associated documentation files (the
"Software"), to deal in the Software without restriction, including
without limitation the rights to use, copy, modify, merge, publish,
distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject to
the following conditions:

The above copyright notice and this permission notice shall be
included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
Modified Copyright (C) 2021 Intel Corporation
   Contacts: Saurabh Kalikar <saurabh.kalikar@intel.com>; 
	Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>; 
	Chirag Jain <chirag@iisc.ac.in>; Heng Li <hli@jimmy.harvard.edu>
*/

#include "mmpriv.h"
#include "kalloc.h"
#include "ksort.h"
#include <stdlib.h>
#include<algorithm>
#include <x86intrin.h>
#include "./metrics/metrics.h"
#include "easyperf.h"
#include "perf_profiler.h"

#ifdef LISA_HASH
#include "lisa_hash.h"
extern lisa_hash<uint64_t, uint64_t> *lh;
#endif
extern uint64_t minimizer_lookup_time;

void mm_seed_mz_flt(void *km, mm128_v *mv, int32_t q_occ_max, float q_occ_frac)
{
	mm128_t *a;
	size_t i, j, st;
	if (mv->n <= q_occ_max || q_occ_frac <= 0.0f || q_occ_max <= 0) return;
	KMALLOC(km, a, mv->n);
	for (i = 0; i < mv->n; ++i)
		a[i].x = mv->a[i].x, a[i].y = i;
	radix_sort_128x(a, a + mv->n);
	for (st = 0, i = 1; i <= mv->n; ++i) {
		if (i == mv->n || a[i].x != a[st].x) {
			int32_t cnt = i - st;
			if (cnt > q_occ_max && cnt > mv->n * q_occ_frac)
				for (j = st; j < i; ++j)
					mv->a[a[j].y].x = 0;
			st = i;
		}
	}
	kfree(km, a);
	for (i = j = 0; i < mv->n; ++i)
		if (mv->a[i].x != 0)
			mv->a[j++] = mv->a[i];
	mv->n = j;
}

mm_seed_t *mm_seed_collect_all(void *km, const mm_idx_t *mi, const mm128_v *mv, int32_t *n_m_, long thread_index)
{
//#ifdef MANUAL_PROFILING
//	uint64_t lookup_start = __rdtsc();
//#endif

	// mi: reference index, mv: minimizers of the query

	// [metrics] - minimizers information
	mm_metrics *mm_info = (mm_metrics*)malloc(mv->n * sizeof(mm_metrics));

#ifdef COLLECT_MMINFO && LISA_HASH
	// Total number of minimizers [metrics]----------------------------------------------------------------
	total_num_mm[thread_index] += mv->n;	// total number of minimizers [metrics]

	char seq[40];
	int64_t found, num_matches;
	
	// Open the file to write the information of the minimizers
    FILE *mm_file = fopen("minimizers_output.csv", "a");
    if (mm_file == NULL) {
        fprintf(stderr, "Error: The minimizers file could not be opened for writing.\n");
        return NULL;
    }

	// Headers of the file
	fprintf(mm_file, "%d distinct minimizers\nSequence,Key,Accesses,Matches,Range adjustments,Found\n", mv->n);
#endif

#ifdef LISA_HASH
//-----------------------------------
	uint64_t** cr_batch = (uint64_t**) malloc((mv->n)*sizeof(uint64_t*));
	int* t_batch = (int*)malloc((mv->n)*sizeof(int));
	uint64_t* minimizers = (uint64_t*) malloc((mv->n)*sizeof(uint64_t));
	int64_t* lisa_pos = (int64_t*) malloc((max(32, (int)mv->n))* sizeof(int64_t));

#ifdef F64
	double key[mv->n];
#endif
#ifdef UINT64
	uint64_t key[mv->n];
#endif

	// iterate over the minimizers of the query (mv)
	for (size_t i = 0; i < mv->n; i++) {
		mm128_t *p = &mv->a[i];
		minimizers[i] = p->x>>8;
		key[i] = minimizers[i];
	}

#ifdef ENABLE_BATCHING
	// minimizers: array of mm keys, mv->n: number of minimizers, 
	// lisa_pos: array to store the positions of mm, 
	// cr_batch: array to store the pointers to the mm in the reference index
	// t_batch: array to store the number of mm in the reference index (hits)

	// ----------------------------------------------------------------------
	// What I have to measure: seeding matches !!!!
	// ----------------------------------------------------------------------
	lh->mm_idx_get_batched(minimizers, mv->n, lisa_pos, cr_batch, t_batch, thread_index, mm_info); 
#endif
//-----------------------------------

#endif


	mm_seed_t *m;
	size_t i;
	int32_t k;
	// matches structure
	m = (mm_seed_t*)kmalloc(km, mv->n * sizeof(mm_seed_t));

	// iterate over the minimizers of the query (mv)
	for (i = k = 0; i < mv->n; ++i) {
		const uint64_t *cr;
		mm_seed_t *q;
		mm128_t *p = &mv->a[i];
		uint32_t q_pos = (uint32_t)p->y, q_span = p->x & 0xff;
		int t;
		// ACCES THE REFERENCE INDEX
#ifdef LISA_HASH
#ifdef ENABLE_BATCHING
		// uses the batched lookup results
		t = t_batch[i];		
		cr = cr_batch[i];
#else
		cr = lh->get_hash_value(p->x>>8, &t, thread_index, &mm_info[i]);
#endif
#else	
		// look up the minimizer in the reference index (mi)
		// cr: pointer to the minimizer in the reference index
		cr = mm_idx_get(mi, p->x>>8, &t, thread_index);
#endif
		
#ifdef COLLECT_MMINFO && LISA_HASH
		// Information for the seed's file
		if (t == 0){
			found = 0;
			num_matches = 0;
		}else{
			found = 1;	// if the minimizer is found in the reference index
			num_matches = t;	// the number of matches of the minimizer
			num_mm_matched[thread_index]++;
		}
		num_exact_matches[thread_index] += t;

		// Sequence of the minimizer
		for(int j = 0; j < strlen(p->seq); j++){
			seq[j] = p->seq[j];
		}

		// Write the information of the seed in the file

#ifdef F64
		fprintf(mm_file, "%.*s,%0.2f,%llu,%d,%llu,%d\n", mi->k, seq, key[i], mm_info[i].lookup_accesses, num_matches, mm_info[i].range_adjustments, found);
#endif
#ifdef UINT64
		fprintf(mm_file, "%.*s,%llu,%llu,%d,%llu,%d\n", mi->k, seq, key[i], mm_info[i].lookup_accesses, num_matches, mm_info[i].range_adjustments, found);
#endif
#endif
		// t: number of minimizers in the reference index (positions)
		if (t == 0) continue;

		// store the minimizer and its details in the matches structure
		q = &m[k++];
		q->q_pos = q_pos, q->q_span = q_span, q->cr = cr, q->n = t, q->seg_id = p->y >> 32;
		q->is_tandem = q->flt = 0;
		if (i > 0 && p->x>>8 == mv->a[i - 1].x>>8) q->is_tandem = 1;
		if (i < mv->n - 1 && p->x>>8 == mv->a[i + 1].x>>8) q->is_tandem = 1;
	}
#ifdef LISA_HASH
	free(cr_batch);
	free(t_batch);
	free(minimizers);
	free(lisa_pos);
#endif


#ifdef COLLECT_MMINFO && LISA_HASH
	fclose(mm_file);
#endif

	*n_m_ = k;
//#ifdef MANUAL_PROFILING
//	minimizer_lookup_time += __rdtsc() - lookup_start;
//#endif
	return m;
}

#define MAX_MAX_HIGH_OCC 128

void mm_seed_select(int32_t n, mm_seed_t *a, int len, int max_occ, int max_max_occ, int dist)
{ // for high-occ minimizers, choose up to max_high_occ in each high-occ streak
	extern void ks_heapdown_uint64_t(size_t i, size_t n, uint64_t*);
	extern void ks_heapmake_uint64_t(size_t n, uint64_t*);
	int32_t i, last0, m;
	uint64_t b[MAX_MAX_HIGH_OCC]; // this is to avoid a heap allocation

	if (n == 0 || n == 1) return;
	for (i = m = 0; i < n; ++i)
		if (a[i].n > max_occ) ++m;
	if (m == 0) return; // no high-frequency k-mers; do nothing
	for (i = 0, last0 = -1; i <= n; ++i) {
		if (i == n || a[i].n <= max_occ) {
			if (i - last0 > 1) {
				int32_t ps = last0 < 0? 0 : (uint32_t)a[last0].q_pos>>1;
				int32_t pe = i == n? len : (uint32_t)a[i].q_pos>>1;
				int32_t j, k, st = last0 + 1, en = i;
				int32_t max_high_occ = (int32_t)((double)(pe - ps) / dist + .499);
				if (max_high_occ > 0) {
					if (max_high_occ > MAX_MAX_HIGH_OCC)
						max_high_occ = MAX_MAX_HIGH_OCC;
					for (j = st, k = 0; j < en && k < max_high_occ; ++j, ++k)
						b[k] = (uint64_t)a[j].n<<32 | j;
					ks_heapmake_uint64_t(k, b); // initialize the binomial heap
					for (; j < en; ++j) { // if there are more, choose top max_high_occ
						if (a[j].n < (int32_t)(b[0]>>32)) { // then update the heap
							b[0] = (uint64_t)a[j].n<<32 | j;
							ks_heapdown_uint64_t(0, k, b);
						}
					}
					for (j = 0; j < k; ++j) a[(uint32_t)b[j]].flt = 1;
				}
				for (j = st; j < en; ++j) a[j].flt ^= 1;
				for (j = st; j < en; ++j)
					if (a[j].n > max_max_occ)
						a[j].flt = 1;
			}
			last0 = i;
		}
	}
}

mm_seed_t *mm_collect_matches(void *km, int *_n_m, int qlen, int max_occ, int max_max_occ, int dist, const mm_idx_t *mi, const mm128_v *mv, int64_t *n_a, int *rep_len, int *n_mini_pos, uint64_t **mini_pos, long thread_index)
{
	// m: minimizers of matches, n_m: number of matches
	int rep_st = 0, rep_en = 0, n_m, n_m0;
	size_t i;
	mm_seed_t *m;
	*n_mini_pos = 0;
	*mini_pos = (uint64_t*)kmalloc(km, mv->n * sizeof(uint64_t));


#ifdef COLLECT_METRICS
	// Lookup execution time [metrics]--------------------------------------------------------------------------------------------------------------------------------------------
	uint64_t time = __rdtsc();

	uint64_t start[num_counters], end[num_counters];
	if (group_counters != -1){
		perf_read_all(start);
	}
#endif
#ifdef TOPDOWN
	// Perf profiling to obtain the topdown plot [metrics]--------------------------------------------------------------------------------------------------------------------------------------------
	PerfCounters counters = start_profiling();
#endif


	m = mm_seed_collect_all(km, mi, mv, &n_m0, thread_index);


#ifdef COLLECT_METRICS
	// Lookup execution time [metrics]--------------------------------------------------------------------------------------------------------------------------------------------
	if (group_counters != -1){
		perf_read_all(end);
		switch (group_counters)
		{
		case 0:
			cycles[thread_index] += end[0] - start[0];
			instructions[thread_index] += end[1] - start[1];
			all_loads[thread_index] += end[2] - start[2];
			all_stores[thread_index] += end[3] - start[3];	
			break;
		case 1:
			llc_references[thread_index] += end[0] - start[0];
			llc_misses[thread_index] += end[1] - start[1];
			cache_references[thread_index] += end[2] - start[2];
			cache_misses[thread_index] += end[3] - start[3];
			break;
		case 2:
			branch_instructions[thread_index] += end[0] - start[0];
			branch_misses[thread_index] += end[1] - start[1];
			retired_branch_instructions[thread_index] += end[2] - start[2];
			mispredicted_branch_instructions[thread_index] += end[3] - start[3];
			break;
		case 3:
			stlb_miss_loads[thread_index] += end[0] - start[0];
			stlb_miss_stores[thread_index] += end[1] - start[1];
			break;
		default:
			break;
		}
	}
	// Obtain the time taken for the lookup of the seeding
	uint64_t exec_time = __rdtsc() - time;
	exec_real_time_lookup[thread_index] += exec_time;	// store the time taken for the lookup of the seeding [metrics]
#endif
#ifdef TOPDOWN
	// Perf profiling to obtain the topdown plot [metrics]--------------------------------------------------------------------------------------------------------------------------------------------
	uint64_t results[8] = {0};
	stop_profiling("collect_seed_hits", counters, results);
	//fprintf(stderr, "mem_slots: %llu\n", results[7]);
	td_counters[thread_index].cycles += results[0];
	td_counters[thread_index].instructions += results[1];
	td_counters[thread_index].cache_misses += results[2];
	td_counters[thread_index].slots += results[3];
	td_counters[thread_index].uops_retired += results[4];
	td_counters[thread_index].backend_slots += results[5];
	td_counters[thread_index].bad_spec_slots += results[6];
	td_counters[thread_index].memory_slots += results[7];
#endif

	// filter out minimizers matches
	if (dist > 0 && max_max_occ > max_occ) {
		mm_seed_select(n_m0, m, qlen, max_occ, max_max_occ, dist);
	} else {
		for (i = 0; i < n_m0; ++i)
			if (m[i].n > max_occ)
				m[i].flt = 1;
	}

	// process the filtered minimizers
	for (i = 0, n_m = 0, *rep_len = 0, *n_a = 0; i < n_m0; ++i) {
		mm_seed_t *q = &m[i];
		//fprintf(stderr, "X\t%d\t%d\t%d\n", q->q_pos>>1, q->n, q->flt);
		if (q->flt) {
			int en = (q->q_pos >> 1) + 1, st = en - q->q_span;
			if (st > rep_en) {
				*rep_len += rep_en - rep_st;
				rep_st = st, rep_en = en;
			} else rep_en = en;
		} else {
			*n_a += q->n;
			(*mini_pos)[(*n_mini_pos)++] = (uint64_t)q->q_span<<32 | q->q_pos>>1;
			m[n_m++] = *q;
		}
	}
	*rep_len += rep_en - rep_st;
	*_n_m = n_m;
	return m;
}
