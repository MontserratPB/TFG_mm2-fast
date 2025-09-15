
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

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <errno.h>
#include "bseq.h"
#include "minimap.h"
#include "mmpriv.h"
#include "ketopt.h"
#include <x86intrin.h>
#include <immintrin.h>
#include <sys/time.h>
#include <string>
#include <map>
#include <stdint.h>
#include <unistd.h>
#include <climits>
#include "./metrics/metrics.h"
#include "easyperf.h"

using namespace std;
uint64_t avg;
uint64_t minimizer_lookup_time, alignment_time, dp_time, rmq_time, rmq_t1, rmq_t2, rmq_t3, rmq_t4;

bool enable_vect_dp_chaining = false;

uint64_t proc_freq; // CPU frequency for profiling data

#ifdef LISA_HASH
#include "lisa_hash.h"				// Include the lisa_hash.h file
lisa_hash<uint64_t, uint64_t> *lh;	// Pointer to a lisa_hash object (hash table with key and value of type uint64_t)
#endif

// New memory allocation approach for alignment optimizations
//
void *km1;
uint64_t km_size = 500000000; // 500 MB
int km_top;

// Memory for alignment end

#define MM_VERSION "2.24-r1122"
#ifdef __linux__
#include <sys/resource.h>
#include <sys/time.h>

void liftrlimit()	// Function used to lift the memory limit
{
	struct rlimit r;
	getrlimit(RLIMIT_AS, &r);
	r.rlim_cur = r.rlim_max;	// Set the current memory limit to the maximum memory limit (removing restrictions on the address space)
	setrlimit(RLIMIT_AS, &r);
}
#else
void liftrlimit() {}
#endif

// Array used to specify long-form command line options
// Each element is a struct with three fields:
// 1. The long-form option name
// 2. Whether the option requires an argument
// 3. The option's short-form equivalent (or a unique integer if no short-form equivalent exists)
// The array must be terminated with an element containing all zeros (as sentinel)
static ko_longopt_t long_options[] = {
	{ "bucket-bits",    ko_required_argument, 300 },
	{ "mb-size",        ko_required_argument, 'K' },
	{ "seed",           ko_required_argument, 302 },
	{ "no-kalloc",      ko_no_argument,       303 },
	{ "print-qname",    ko_no_argument,       304 },
	{ "no-self",        ko_no_argument,       'D' },
	{ "print-seeds",    ko_no_argument,       306 },
	{ "max-chain-skip", ko_required_argument, 307 },
	{ "min-dp-len",     ko_required_argument, 308 },
	{ "print-aln-seq",  ko_no_argument,       309 },
	{ "splice",         ko_no_argument,       310 },
	{ "cost-non-gt-ag", ko_required_argument, 'C' },
	{ "no-long-join",   ko_no_argument,       312 },
	{ "sr",             ko_no_argument,       313 },
	{ "frag",           ko_required_argument, 314 },
	{ "secondary",      ko_required_argument, 315 },
	{ "cs",             ko_optional_argument, 316 },
	{ "end-bonus",      ko_required_argument, 317 },
	{ "no-pairing",     ko_no_argument,       318 },
	{ "splice-flank",   ko_required_argument, 319 },
	{ "idx-no-seq",     ko_no_argument,       320 },
	{ "end-seed-pen",   ko_required_argument, 321 },
	{ "for-only",       ko_no_argument,       322 },
	{ "rev-only",       ko_no_argument,       323 },
	{ "heap-sort",      ko_required_argument, 324 },
	{ "all-chain",      ko_no_argument,       'P' },
	{ "dual",           ko_required_argument, 326 },
	{ "max-clip-ratio", ko_required_argument, 327 },
	{ "min-occ-floor",  ko_required_argument, 328 },
	{ "MD",             ko_no_argument,       329 },
	{ "lj-min-ratio",   ko_required_argument, 330 },
	{ "score-N",        ko_required_argument, 331 },
	{ "eqx",            ko_no_argument,       332 },
	{ "paf-no-hit",     ko_no_argument,       333 },
	{ "split-prefix",   ko_required_argument, 334 },
	{ "no-end-flt",     ko_no_argument,       335 },
	{ "hard-mask-level",ko_no_argument,       336 },
	{ "cap-sw-mem",     ko_required_argument, 337 },
	{ "max-qlen",       ko_required_argument, 338 },
	{ "max-chain-iter", ko_required_argument, 339 },
	{ "junc-bed",       ko_required_argument, 340 },
	{ "junc-bonus",     ko_required_argument, 341 },
	{ "sam-hit-only",   ko_no_argument,       342 },
	{ "chain-gap-scale",ko_required_argument, 343 },
	{ "alt",            ko_required_argument, 344 },
	{ "alt-drop",       ko_required_argument, 345 },
	{ "mask-len",       ko_required_argument, 346 },
	{ "rmq",            ko_optional_argument, 347 },
	{ "qstrand",        ko_no_argument,       348 },
	{ "cap-kalloc",     ko_required_argument, 349 },
	{ "q-occ-frac",     ko_required_argument, 350 },
	{ "chain-skip-scale",ko_required_argument,351 },
	{ "print-chains",   ko_no_argument,       352 },
	{ "no-hash-name",   ko_no_argument,       353 },
	{ "help",           ko_no_argument,       'h' },
	{ "max-intron-len", ko_required_argument, 'G' },
	{ "version",        ko_no_argument,       'V' },
	{ "min-count",      ko_required_argument, 'n' },
	{ "min-chain-score",ko_required_argument, 'm' },
	{ "mask-level",     ko_required_argument, 'M' },
	{ "min-dp-score",   ko_required_argument, 's' },
	{ "sam",            ko_no_argument,       'a' },
	{ 0, 0, 0 }
};

// Function used to parse numerical strings that include suffixes as k,m,g and convert them to integers
static inline int64_t mm_parse_num2(const char *str, char **q)
{
	double x;
	char *p;
	// Convert string to double and p points to the first character not converted (if you have 100k then p will point to k)
	x = strtod(str, &p);
	// Check if the character pointed by p is 'G', 'M' or 'K' and multiply x by 1e9, 1e6 or 1e3 respectively
	if (*p == 'G' || *p == 'g') x *= 1e9, ++p;
	else if (*p == 'M' || *p == 'm') x *= 1e6, ++p;
	else if (*p == 'K' || *p == 'k') x *= 1e3, ++p;
	if (q) *q = p;
	return (int64_t)(x + .499);
}

static inline int64_t mm_parse_num(const char *str)
{
	return mm_parse_num2(str, 0);
}

// Function used to ensure that only valid "yes" or "no" arguments are accepted for the specified long_option
static inline void yes_or_no(mm_mapopt_t *opt, int64_t flag, int long_idx, const char *arg, int yes_to_set)
{
	if (yes_to_set) {
		if (strcmp(arg, "yes") == 0 || strcmp(arg, "y") == 0) opt->flag |= flag;
		else if (strcmp(arg, "no") == 0 || strcmp(arg, "n") == 0) opt->flag &= ~flag;
		else fprintf(stderr, "[WARNING]\033[1;31m option '--%s' only accepts 'yes' or 'no'.\033[0m\n", long_options[long_idx].name);
	} else {
		if (strcmp(arg, "yes") == 0 || strcmp(arg, "y") == 0) opt->flag &= ~flag;
		else if (strcmp(arg, "no") == 0 || strcmp(arg, "n") == 0) opt->flag |= flag;
		else fprintf(stderr, "[WARNING]\033[1;31m option '--%s' only accepts 'yes' or 'no'.\033[0m\n", long_options[long_idx].name);
	}
}

int main(int argc, char *argv[])
{
	// Set the CPU frequency
	uint64_t tim = __rdtsc();
	sleep(1);
	proc_freq = __rdtsc() - tim;

#ifdef PARALLEL_CHAINING
	enable_vect_dp_chaining = true;
#endif


#if (__AVX512BW__)
	fprintf(stderr, "Available AVX512 mode!!\n");	

#elif (__AVX2__)
	fprintf(stderr, "Available AVX2 mode!!\n");

#elif (__AVX__)
	fprintf(stderr, "Available AVX mode!!\n");

#elif (__SSE4_2__)
	fprintf(stderr, "Available SSE4.2 mode!!\n");

#elif (__SSE4_1__)
	fprintf(stderr, "Available SSE4.1 mode!!\n");

#endif
#ifdef VECTORIZE
	fprintf(stderr, "Executing in VECTORIZE mode!!\n");
#else
	fprintf(stderr, "Executing in NOT vectorize mode!!\n");
#endif		
#ifdef ENABLE_PREFETCH
	fprintf(stderr, "Executing with PREFETCHING!!\n");
#else
	fprintf(stderr, "Executing WITHOUT prefetching!!\n");
#endif
#ifdef ENABLE_BATCHING
	fprintf(stderr, "Executing with BATCHING!!\n");
#else
	fprintf(stderr, "Executing WITHOUT batching!!\n");
#endif
#ifdef F64
	fprintf(stderr, "Executing with key_type F64!!\n");
#else
	fprintf(stderr, "Executing with key_type UINT64!!\n");
#endif
	fprintf(stderr, "-----------------------------\n");

	// String containing all the short-form options that minimap2 accepts (if an option requires an argument, a colon is added after the option)
	const char *opt_str = "2aSDw:k:K:t:r:f:Vv:g:G:I:d:XT:s:x:Hcp:M:n:z:A:B:O:E:m:N:Qu:R:l:hF:LC:yYPo:e:U:";
	ketopt_t o = KETOPT_INIT;
	mm_mapopt_t opt;
	mm_idxopt_t ipt;
	int i, c, n_threads = 3, n_parts, old_best_n = -1;
	char *fnw = 0, *rg = 0, *junc_bed = 0, *s, *alt_list = 0;
	FILE *fp_help = stderr;
	mm_idx_reader_t *idx_rdr;
	mm_idx_t *mi;		// mi : Pointer to the minimap2 index

	mm_verbose = 3;
	liftrlimit();
	mm_realtime0 = realtime();	// Get the current time in seconds
	mm_set_opt(0, &ipt, &opt);	// Function used to set the values for the index and mapping options -> since the first argument is 0, the default values are used
	string preset_arg = "";

	// --> PROCESS COMMAND LINE ARGUMENTS <--
	// ketopt -> used to parse command line options
	// The function returns the next option character found in the command line
	// Continue parsing the command line until all options have been processed
	while ((c = ketopt(&o, argc, argv, 1, opt_str, long_options)) >= 0) { // test command line options and apply option -x/preset first
		if (c == 'x') {  // -x: preset, option used to apply a preset by the user
			preset_arg +=  (string) o.arg; // o.arg contains the argument for the option, in this case the preset name
			if (mm_set_opt(o.arg, &ipt, &opt) < 0) {	// Indicates that the preset is not valid/unrecognized
				fprintf(stderr, "[ERROR] unknown preset '%s'\n", o.arg);
				return 1;
			}
		} else if (c == ':') {	// An option requiring an argument was provided without the argument
			fprintf(stderr, "[ERROR] missing option argument\n");
			return 1;
		} else if (c == '?') {	// Unknown option was encountered
			fprintf(stderr, "[ERROR] unknown option in \"%s\"\n", argv[o.i - 1]);
			return 1;
		}
	}
	o = KETOPT_INIT;	// Reset the ketopt_t structure to its initial state

	// Continue parsing the command line options
	while ((c = ketopt(&o, argc, argv, 1, opt_str, long_options)) >= 0) {
		// Short-form options, the corresponding values are parsed and stored in the appropriate variables
		if (c == 'w') ipt.w = atoi(o.arg);
		else if (c == 'k') ipt.k = atoi(o.arg);
		else if (c == 'H') ipt.flag |= MM_I_HPC;
		else if (c == 'd') fnw = o.arg; // the above are indexing related options, except -I
		else if (c == 't') n_threads = atoi(o.arg);
		else if (c == 'v') mm_verbose = atoi(o.arg);
		else if (c == 'g') opt.max_gap = (int)mm_parse_num(o.arg);
		else if (c == 'G') mm_mapopt_max_intron_len(&opt, (int)mm_parse_num(o.arg));
		else if (c == 'F') opt.max_frag_len = (int)mm_parse_num(o.arg);
		else if (c == 'N') old_best_n = opt.best_n, opt.best_n = atoi(o.arg);
		else if (c == 'p') opt.pri_ratio = atof(o.arg);
		else if (c == 'M') opt.mask_level = atof(o.arg);
		else if (c == 'c') /* klocwork fix */ opt.flag |= (int64_t)MM_F_OUT_CG | (int64_t)MM_F_CIGAR;
		else if (c == 'D') opt.flag |= MM_F_NO_DIAG;
		else if (c == 'P') opt.flag |= MM_F_ALL_CHAINS;
		else if (c == 'X') opt.flag |= MM_F_ALL_CHAINS | MM_F_NO_DIAG | MM_F_NO_DUAL | MM_F_NO_LJOIN; // -D -P --no-long-join --dual=no
		else if (c == 'a') opt.flag |= MM_F_OUT_SAM | MM_F_CIGAR;
		else if (c == 'Q') opt.flag |= MM_F_NO_QUAL;
		else if (c == 'Y') opt.flag |= MM_F_SOFTCLIP;
		else if (c == 'L') opt.flag |= MM_F_LONG_CIGAR;
		else if (c == 'y') opt.flag |= MM_F_COPY_COMMENT;
		else if (c == 'T') opt.sdust_thres = atoi(o.arg);
		else if (c == 'n') opt.min_cnt = atoi(o.arg);
		else if (c == 'm') opt.min_chain_score = atoi(o.arg);
		else if (c == 'A') opt.a = atoi(o.arg);
		else if (c == 'B') opt.b = atoi(o.arg);
		else if (c == 's') opt.min_dp_max = atoi(o.arg);
		else if (c == 'C') opt.noncan = atoi(o.arg);
		else if (c == 'I') ipt.batch_size = mm_parse_num(o.arg);
		else if (c == 'K') opt.mini_batch_size = mm_parse_num(o.arg);
		else if (c == 'e') opt.occ_dist = mm_parse_num(o.arg);
		else if (c == 'R') rg = o.arg;
		else if (c == 'l') group_counters = atoi(o.arg);
		else if (c == 'h') fp_help = stdout;
		else if (c == '2') opt.flag |= MM_F_2_IO_THREADS;
		else if (c == 'o') {
			if (strcmp(o.arg, "-") != 0) {
				if (freopen(o.arg, "wb", stdout) == NULL) {
					fprintf(stderr, "[ERROR]\033[1;31m failed to write the output to file '%s'\033[0m: %s\n", o.arg, strerror(errno));
					exit(1);
				}
			}
		}
		// Long-form options, the corresponding values are parsed and stored in the appropriate variables
		else if (c == 300) ipt.bucket_bits = atoi(o.arg); // --bucket-bits
		else if (c == 302) opt.seed = atoi(o.arg); // --seed
		else if (c == 303) mm_dbg_flag |= MM_DBG_NO_KALLOC; // --no-kalloc
		else if (c == 304) mm_dbg_flag |= MM_DBG_PRINT_QNAME; // --print-qname
		else if (c == 306) mm_dbg_flag |= MM_DBG_PRINT_QNAME | MM_DBG_PRINT_SEED, n_threads = 1; // --print-seed
		else if (c == 307) opt.max_chain_skip = atoi(o.arg); // --max-chain-skip
		else if (c == 339) opt.max_chain_iter = atoi(o.arg); // --max-chain-iter
		else if (c == 308) opt.min_ksw_len = atoi(o.arg); // --min-dp-len
		else if (c == 309) mm_dbg_flag |= MM_DBG_PRINT_QNAME | MM_DBG_PRINT_ALN_SEQ, n_threads = 1; // --print-aln-seq
		else if (c == 310) opt.flag |= MM_F_SPLICE; // --splice
		else if (c == 312) opt.flag |= MM_F_NO_LJOIN; // --no-long-join
		else if (c == 313) opt.flag |= MM_F_SR; // --sr
		else if (c == 317) opt.end_bonus = atoi(o.arg); // --end-bonus
		else if (c == 318) opt.flag |= MM_F_INDEPEND_SEG; // --no-pairing
		else if (c == 320) ipt.flag |= MM_I_NO_SEQ; // --idx-no-seq
		else if (c == 321) opt.anchor_ext_shift = atoi(o.arg); // --end-seed-pen
		else if (c == 322) opt.flag |= MM_F_FOR_ONLY; // --for-only
		else if (c == 323) opt.flag |= MM_F_REV_ONLY; // --rev-only
		else if (c == 327) opt.max_clip_ratio = atof(o.arg); // --max-clip-ratio
		else if (c == 328) opt.min_mid_occ = atoi(o.arg); // --min-occ-floor
		else if (c == 329) opt.flag |= MM_F_OUT_MD; // --MD
		else if (c == 331) opt.sc_ambi = atoi(o.arg); // --score-N
		else if (c == 332) opt.flag |= MM_F_EQX; // --eqx
		else if (c == 333) opt.flag |= MM_F_PAF_NO_HIT; // --paf-no-hit
		else if (c == 334) opt.split_prefix = o.arg; // --split-prefix
		else if (c == 335) opt.flag |= MM_F_NO_END_FLT; // --no-end-flt
		else if (c == 336) opt.flag |= MM_F_HARD_MLEVEL; // --hard-mask-level
		else if (c == 337) opt.max_sw_mat = mm_parse_num(o.arg); // --cap-sw-mat
		else if (c == 338) opt.max_qlen = mm_parse_num(o.arg); // --max-qlen
		else if (c == 340) junc_bed = o.arg; // --junc-bed
		else if (c == 341) opt.junc_bonus = atoi(o.arg); // --junc-bonus
		else if (c == 342) opt.flag |= MM_F_SAM_HIT_ONLY; // --sam-hit-only
		else if (c == 343) opt.chain_gap_scale = atof(o.arg); // --chain-gap-scale
		else if (c == 351) opt.chain_skip_scale = atof(o.arg); // --chain-skip-scale
		else if (c == 344) alt_list = o.arg; // --alt
		else if (c == 345) opt.alt_drop = atof(o.arg); // --alt-drop
		else if (c == 346) opt.mask_len = mm_parse_num(o.arg); // --mask-len
		else if (c == 348) opt.flag |= MM_F_QSTRAND | MM_F_NO_INV; // --qstrand
		else if (c == 349) opt.cap_kalloc = mm_parse_num(o.arg); // --cap-kalloc
		else if (c == 350) opt.q_occ_frac = atof(o.arg); // --q-occ-frac
		else if (c == 352) mm_dbg_flag |= MM_DBG_PRINT_CHAIN; // --print-chains
		else if (c == 353) opt.flag |= MM_F_NO_HASH_NAME; // --no-hash-name
		else if (c == 330) {
			fprintf(stderr, "[WARNING] \033[1;31m --lj-min-ratio has been deprecated.\033[0m\n");
		} else if (c == 314) { // --frag
			yes_or_no(&opt, MM_F_FRAG_MODE, o.longidx, o.arg, 1);
		} else if (c == 315) { // --secondary
			yes_or_no(&opt, MM_F_NO_PRINT_2ND, o.longidx, o.arg, 0);
		} else if (c == 316) { // --cs
			opt.flag |= MM_F_OUT_CS | MM_F_CIGAR;
			if (o.arg == 0 || strcmp(o.arg, "short") == 0) {
				opt.flag &= ~MM_F_OUT_CS_LONG;
			} else if (strcmp(o.arg, "long") == 0) {
				opt.flag |= MM_F_OUT_CS_LONG;
			} else if (strcmp(o.arg, "none") == 0) {
				opt.flag &= ~MM_F_OUT_CS;
			} else if (mm_verbose >= 2) {
				fprintf(stderr, "[WARNING]\033[1;31m --cs only takes 'short' or 'long'. Invalid values are assumed to be 'short'.\033[0m\n");
			}
		} else if (c == 319) { // --splice-flank
			yes_or_no(&opt, MM_F_SPLICE_FLANK, o.longidx, o.arg, 1);
		} else if (c == 324) { // --heap-sort
			yes_or_no(&opt, MM_F_HEAP_SORT, o.longidx, o.arg, 1);
		} else if (c == 326) { // --dual
			yes_or_no(&opt, MM_F_NO_DUAL, o.longidx, o.arg, 0);
		} else if (c == 347) { // --rmq
			yes_or_no(&opt, MM_F_RMQ, o.longidx, o.arg, 1);
		} else if (c == 'S') {
			opt.flag |= MM_F_OUT_CS | MM_F_CIGAR | MM_F_OUT_CS_LONG;
			if (mm_verbose >= 2)
				fprintf(stderr, "[WARNING]\033[1;31m option -S is deprecated and may be removed in future. Please use --cs=long instead.\033[0m\n");
		} else if (c == 'V') {
			puts(MM_VERSION);
			return 0;
		} else if (c == 'r') {
			opt.bw = (int)mm_parse_num2(o.arg, &s);
			if (*s == ',') opt.bw_long = (int)mm_parse_num2(s + 1, &s);
		} else if (c == 'U') {
			opt.min_mid_occ = strtol(o.arg, &s, 10);
			if (*s == ',') opt.max_mid_occ = strtol(s + 1, &s, 10);
		} else if (c == 'f') {
			double x;
			char *p;
			x = strtod(o.arg, &p);
			if (x < 1.0) opt.mid_occ_frac = x, opt.mid_occ = 0;
			else opt.mid_occ = (int)(x + .499);
			if (*p == ',') opt.max_occ = (int)(strtod(p+1, &p) + .499);
		} else if (c == 'u') {
			if (*o.arg == 'b') opt.flag |= MM_F_SPLICE_FOR|MM_F_SPLICE_REV; // both strands
			else if (*o.arg == 'f') opt.flag |= MM_F_SPLICE_FOR, opt.flag &= ~MM_F_SPLICE_REV; // match GT-AG
			else if (*o.arg == 'r') opt.flag |= MM_F_SPLICE_REV, opt.flag &= ~MM_F_SPLICE_FOR; // match CT-AC (reverse complement of GT-AG)
			else if (*o.arg == 'n') opt.flag &= ~(MM_F_SPLICE_FOR|MM_F_SPLICE_REV); // don't try to match the GT-AG signal
			else {
				fprintf(stderr, "[ERROR]\033[1;31m unrecognized cDNA direction\033[0m\n");
				return 1;
			}
		} else if (c == 'z') {
			opt.zdrop = opt.zdrop_inv = strtol(o.arg, &s, 10);
			if (*s == ',') opt.zdrop_inv = strtol(s + 1, &s, 10);
		} else if (c == 'O') {
			opt.q = opt.q2 = strtol(o.arg, &s, 10);
			if (*s == ',') opt.q2 = strtol(s + 1, &s, 10);
		} else if (c == 'E') {
			opt.e = opt.e2 = strtol(o.arg, &s, 10);
			if (*s == ',') opt.e2 = strtol(s + 1, &s, 10);
		}
	} //ENDWHILE

	// Check if the --splice option is used with --frag (conflicting options, cannot be used together)
	if ((opt.flag & MM_F_SPLICE) && (opt.flag & MM_F_FRAG_MODE)) {
		fprintf(stderr, "[ERROR]\033[1;31m --splice and --frag should not be specified at the same time.\033[0m\n");
		return 1;
	}
	
	// Check if the fnw is not set (-d) and if the MM_F_CIGAR flag is not set (--cs output in PAF format)
	if (!fnw && !(opt.flag&MM_F_CIGAR))
		ipt.flag |= MM_I_NO_SEQ;	// Set the MM_I_NO_SEQ flag in the index options (no sequence data be included in the output)
	
	// Validations checks on the options
	if (mm_check_opt(&ipt, &opt) < 0)
		return 1;

	// Check if best_n is set to 0 and in this case, adjust it to the previous value	
	if (opt.best_n == 0) {
		fprintf(stderr, "[WARNING]\033[1;31m changed '-N 0' to '-N %d --secondary=no'.\033[0m\n", old_best_n);
		opt.best_n = old_best_n, opt.flag |= MM_F_NO_PRINT_2ND;
	}

	// Display the help message if the help option is set or when the program is invoked without necessary arguments
	if (argc == o.ind || fp_help == stdout) {
		fprintf(fp_help, "Usage: minimap2 [options] <target.fa>|<target.idx> [query.fa] [...]\n");
		fprintf(fp_help, "Options:\n");
		fprintf(fp_help, "  Indexing:\n");
		fprintf(fp_help, "    -H           use homopolymer-compressed k-mer (preferrable for PacBio)\n");
		fprintf(fp_help, "    -k INT       k-mer size (no larger than 28) [%d]\n", ipt.k);
		fprintf(fp_help, "    -w INT       minimizer window size [%d]\n", ipt.w);
		fprintf(fp_help, "    -I NUM       split index for every ~NUM input bases [4G]\n");
		fprintf(fp_help, "    -d FILE      dump index to FILE []\n");
		fprintf(fp_help, "  Mapping:\n");
		fprintf(fp_help, "    -f FLOAT     filter out top FLOAT fraction of repetitive minimizers [%g]\n", opt.mid_occ_frac);
		fprintf(fp_help, "    -g NUM       stop chain enlongation if there are no minimizers in INT-bp [%d]\n", opt.max_gap);
		fprintf(fp_help, "    -G NUM       max intron length (effective with -xsplice; changing -r) [200k]\n");
		fprintf(fp_help, "    -F NUM       max fragment length (effective with -xsr or in the fragment mode) [800]\n");
		fprintf(fp_help, "    -r NUM[,NUM] chaining/alignment bandwidth and long-join bandwidth [%d,%d]\n", opt.bw, opt.bw_long);
		fprintf(fp_help, "    -n INT       minimal number of minimizers on a chain [%d]\n", opt.min_cnt);
		fprintf(fp_help, "    -m INT       minimal chaining score (matching bases minus log gap penalty) [%d]\n", opt.min_chain_score);
//		fprintf(fp_help, "    -T INT       SDUST threshold; 0 to disable SDUST [%d]\n", opt.sdust_thres); // TODO: this option is never used; might be buggy
		fprintf(fp_help, "    -X           skip self and dual mappings (for the all-vs-all mode)\n");
		fprintf(fp_help, "    -p FLOAT     min secondary-to-primary score ratio [%g]\n", opt.pri_ratio);
		fprintf(fp_help, "    -N INT       retain at most INT secondary alignments [%d]\n", opt.best_n);
		fprintf(fp_help, "  Alignment:\n");
		fprintf(fp_help, "    -A INT       matching score [%d]\n", opt.a);
		fprintf(fp_help, "    -B INT       mismatch penalty (larger value for lower divergence) [%d]\n", opt.b);
		fprintf(fp_help, "    -O INT[,INT] gap open penalty [%d,%d]\n", opt.q, opt.q2);
		fprintf(fp_help, "    -E INT[,INT] gap extension penalty; a k-long gap costs min{O1+k*E1,O2+k*E2} [%d,%d]\n", opt.e, opt.e2);
		fprintf(fp_help, "    -z INT[,INT] Z-drop score and inversion Z-drop score [%d,%d]\n", opt.zdrop, opt.zdrop_inv);
		fprintf(fp_help, "    -s INT       minimal peak DP alignment score [%d]\n", opt.min_dp_max);
		fprintf(fp_help, "    -u CHAR      how to find GT-AG. f:transcript strand, b:both strands, n:don't match GT-AG [n]\n");
		fprintf(fp_help, "  Input/Output:\n");
		fprintf(fp_help, "    -a           output in the SAM format (PAF by default)\n");
		fprintf(fp_help, "    -o FILE      output alignments to FILE [stdout]\n");
		fprintf(fp_help, "    -L           write CIGAR with >65535 ops at the CG tag\n");
		fprintf(fp_help, "    -R STR       SAM read group line in a format like '@RG\\tID:foo\\tSM:bar' []\n");
		fprintf(fp_help, "    -c           output CIGAR in PAF\n");
		fprintf(fp_help, "    --cs[=STR]   output the cs tag; STR is 'short' (if absent) or 'long' [none]\n");
		fprintf(fp_help, "    --MD         output the MD tag\n");
		fprintf(fp_help, "    --eqx        write =/X CIGAR operators\n");
		fprintf(fp_help, "    -Y           use soft clipping for supplementary alignments\n");
		fprintf(fp_help, "    -t INT       number of threads [%d]\n", n_threads);
		fprintf(fp_help, "    -K NUM       minibatch size for mapping [500M]\n");
//		fprintf(fp_help, "    -v INT       verbose level [%d]\n", mm_verbose);
		fprintf(fp_help, "    --version    show version number\n");
		fprintf(fp_help, "  Preset:\n");
		fprintf(fp_help, "    -x STR       preset (always applied before other options; see minimap2.1 for details) []\n");
		fprintf(fp_help, "                 - map-pb/map-ont - PacBio CLR/Nanopore vs reference mapping\n");
		fprintf(fp_help, "                 - map-hifi - PacBio HiFi reads vs reference mapping\n");
		fprintf(fp_help, "                 - ava-pb/ava-ont - PacBio/Nanopore read overlap\n");
		fprintf(fp_help, "                 - asm5/asm10/asm20 - asm-to-ref mapping, for ~0.1/1/5%% sequence divergence\n");
		fprintf(fp_help, "                 - splice/splice:hq - long-read/Pacbio-CCS spliced alignment\n");
		fprintf(fp_help, "                 - sr - genomic short-read mapping\n");
		fprintf(fp_help, "\nSee `man ./minimap2.1' for detailed description of these and other advanced command-line options.\n");
		return fp_help == stdout? 0 : 1;
	}

	// --> FILES VERIFICATION <--

	// Check if the program is running in "sr" (short read) mode and if more than 2 query files are provided (o.ind is the index of the first non-option argument)
	// sr mode is used to map short reads against a reference
	if ((opt.flag & MM_F_SR) && argc - o.ind > 3) {
		fprintf(stderr, "[ERROR] incorrect input: in the sr mode, please specify no more than two query files.\n");
		return 1;
	}

	// preset_arg: contains the name of the file that stores the built learned hash table INDEX
	preset_arg = (string)argv[o.ind] + "_" + preset_arg + "_minimizers_key_value_sorted";
	
	// Open the first file indicated (index file) and check if it was opened successfully
	idx_rdr = mm_idx_reader_open(argv[o.ind], &ipt, fnw);
	if (idx_rdr == 0) {
		fprintf(stderr, "[ERROR] failed to open file '%s': %s\n", argv[o.ind], strerror(errno));
		return 1;
	}

	// Check if the index file is not an index file (is_idx is set to 0) and if the query file is not provided
	// If is_idx is set to 0, the index file is the reference database file and the query file is required
	// If the query file is not provided, an error message is displayed (missing input because non-option arg < 2)
	if (!idx_rdr->is_idx && fnw == 0 && argc - o.ind < 2) {
		fprintf(stderr, "[ERROR] missing input: please specify a query file to map or option -d to keep the index\n");
		mm_idx_reader_close(idx_rdr);
		return 1;
	}
	if (opt.best_n == 0 && (opt.flag&MM_F_CIGAR) && mm_verbose >= 2)
		fprintf(stderr, "[WARNING]\033[1;31m `-N 0' reduces alignment accuracy. Please use --secondary=no to suppress secondary alignments.\033[0m\n");
	// klocwork fix
	assert(n_threads > 0 && n_threads < INT_MAX);
	
	// ---------------------------------------------------------------------------------------------------
	// --> INDEX LOADING OR BUILDING <--
	// ---------------------------------------------------------------------------------------------------

	// WHILE loop that iterates over the index
	// mm_idx_reader_read -> used to read the index file or build the index
	// If an index file is provided, the index is read from the file
	// If an index file is not provided, the index is built from the reference database file
	// The function only returns an index for part of the sequences so needs to be repeated until all sequences are readed
	// ---------------------------------------------------------------------------------------------------
	// ---------------------------------------- mm_idx_reader_read ---------------------------------------
	// ---------------------------------------------------------------------------------------------------
	// In learned index mode, the index is loaded from the prebuilt index file
	if (remove("minimizers_output.csv") == 0) {
		fprintf(stderr, "[minimizers_output.csv] File deleted successfully\n");
	}

	// Perf profiling
	switch (group_counters)
	{
	case 0:
		set_metrics_values(n_threads, 4);	// Set the number of threads to be used and the number of counters 
		perf_init(num_counters, EV_CYCLES, EV_INSTR, MEM_INST_RETIRED_ALL_LOADS, MEM_INST_RETIRED_ALL_STORES);
		break;
	case 1:
		set_metrics_values(n_threads, 4);	// Set the number of threads to be used and the number of counters 
		perf_init(num_counters, LLC_REFERENCES, LLC_MISSES, CACHE_REFERENCES, CACHE_MISSES);
		break;
	case 2:
		set_metrics_values(n_threads, 4);	// Set the number of threads to be used and the number of counters 
		perf_init(num_counters, BRANCH_INSTRUCTIONS, BRANCH_MISSES, BRANCH_INSTRUCTIONS_RETIRED, MISPREDICTED_BRANCH_RETIRED);
		break;
	case 3:
		set_metrics_values(n_threads, 2);	// Set the number of threads to be used and the number of counters 
		perf_init(num_counters, MEM_INST_RETIRED_STLB_MISS_LOADS, MEM_INST_RETIRED_STLB_MISS_STORES);
		break;
	case -1:	// if group_counters == -1 we don't profile
		set_metrics_values(n_threads, 0);
		break;	
	default:
		fprintf(stderr, "[ERROR] \033[1;31m invalid value for the group_counters variable\033[0m\n");
		return 1;
		break;
	}

	uint64_t ini_time = __rdtsc();
	while ((mi = mm_idx_reader_read(idx_rdr, n_threads)) != 0) {
		int ret;
		// The prebuilt index doesn't contain sequences
		if ((opt.flag & MM_F_CIGAR) && (mi->flag & MM_I_NO_SEQ)) {
			fprintf(stderr, "[ERROR] the prebuilt index doesn't contain sequences.\n");
			mm_idx_destroy(mi);
			mm_idx_reader_close(idx_rdr);
			return 1;
		}

		// Check if the output has to be in SAM format and if the index has only one part
		// If the index has only one part, the SAM header is written
		if ((opt.flag & MM_F_OUT_SAM) && idx_rdr->n_parts == 1) {
			if (mm_idx_reader_eof(idx_rdr)) {	// Check if the end of the index file has been reached
				if (opt.split_prefix == 0)
					// Write the SAM header with the index
					ret = mm_write_sam_hdr(mi, rg, MM_VERSION, argc, argv);
				else
					// Write the SAM header without the index and with the split prefix
					ret = mm_write_sam_hdr(0, rg, MM_VERSION, argc, argv);
			} else {
				// Since the end of the index file has not been reached, this means that the index is a multi-part index
				ret = mm_write_sam_hdr(0, rg, MM_VERSION, argc, argv);
				if (opt.split_prefix == 0 && mm_verbose >= 2)
					fprintf(stderr, "[WARNING]\033[1;31m For a multi-part index, no @SQ lines will be outputted. Please use --split-prefix.\033[0m\n");
			}
			// Check if the SAM header was not written successfully
			// If the SAM header was not written successfully, the index is destroyed and the program is terminated
			if (ret != 0) {
				mm_idx_destroy(mi);
				mm_idx_reader_close(idx_rdr);
				return 1;
			}
		}

		// Provide information about the index loading or building process
		if (mm_verbose >= 3)
			fprintf(stderr, "[M::%s::%.3f*%.2f] loaded/built the index for %d target sequence(s)\n",
					__func__, realtime() - mm_realtime0, cputime() / (realtime() - mm_realtime0), mi->n_seq);
		
		// Check if the mapping options have been updated
		if (argc != o.ind + 1) mm_mapopt_update(&opt, mi);
		
		// If the verbose level is set to 3, the index statistics will be displayed
		if (mm_verbose >= 3) mm_idx_stat(mi);
#ifdef LISA_INDEX	// For the case of the LISA index
		mm_idx_dump_hash(preset_arg.c_str(), mi);	// Processes the index and stores the hash table in a file
#endif
		// If a junction BED file is provided, attempt to read the file
		if (junc_bed) mm_idx_bed_read(mi, junc_bed, 1);	
		// If an alternative index list is provided, attempt to read the list
		if (alt_list) mm_idx_alt_read(mi, alt_list);

		// Check if query files are provided (o.ind correspond to the first non-option argument which is the reference sequence file)
		if (argc - (o.ind + 1) == 0) {
			mm_idx_destroy(mi);	// Destroy the index
			continue; // no query files
		}
		ret = 0;	// Variable used to store the return value of the mapping functions

// ----------------------------------------------------------------------------------------------------------------
// ----------------------------------------------- LISA INDEX HASH ------------------------------------------------
// ----------------------------------------------------------------------------------------------------------------
#ifdef LISA_HASH
	fprintf(stderr, "Using LISA_HASH..\n");
	mm_idx_destroy_mm_hash(mi);		// Destruction of any existing hash
	char* prefix;
	lh = new lisa_hash<uint64_t, uint64_t>(preset_arg, prefix); // Instantiate the LISA hash by providing the built index file (preset_arg)
	fprintf(stderr, "Loading done.\n");
//	total_time =  __rdtsc();
//	fprintf(stderr, "\nIndexing Real time: %.3f sec;\n", realtime() - mapping_time);
#endif
	mm_realtime0 = realtime();
		if (!(opt.flag & MM_F_FRAG_MODE)) {
			// No --frag option is set, the query files are mapped one by one
			// The mapping is performed by the mm_map_file function
			for (i = o.ind + 1; i < argc; ++i) {
				ret = mm_map_file(mi, argv[i], &opt, n_threads);
				// Check if the mapping was not successful
				if (ret < 0) break;
			}
		} else {
			// The --frag option is set, the query files are mapped as fragments
			ret = mm_map_file_frag(mi, argc - (o.ind + 1), (const char**)&argv[o.ind + 1], &opt, n_threads);
		}

// Destroy the index after the mapping is completed, ensuring that memory is properly managed
		//mm_idx_destroy(mi);
//klocwork fix
#ifdef LISA_HASH
		mm_idx_destroy_seq(mi);
#else
		mm_idx_destroy(mi);
#endif
		
		// Check if the mapping was not successful
		// If the mapping was not successful, an error message is displayed and the program is terminated
		if (ret < 0) {
			fprintf(stderr, "ERROR: failed to map the query file\n");
			exit(EXIT_FAILURE);
		}
	}
	// ENDWHILE

	n_parts = idx_rdr->n_parts;
	mm_idx_reader_close(idx_rdr);	// Close the index file and free the memory allocated for the index reader

	// Check if the split_prefix option is set
	if (opt.split_prefix)
		// Merge the split output files
		mm_split_merge(argc - (o.ind + 1), (const char**)&argv[o.ind + 1], &opt, n_parts);

	// Check if the output was written successfully
	if (fflush(stdout) == EOF) {
		perror("[ERROR] failed to write the results");
		exit(EXIT_FAILURE);
	}
	uint64_t total_exec_time_mm2f = __rdtsc() - ini_time;	// Calculate the total execution time of the mm2-fast application
	// ---------------------------------------------------------------------------------------------------
	// ---------------------------------------------- METRICS --------------------------------------------
	// ---------------------------------------------------------------------------------------------------
	// Open the file to write the metrics information
	char filename[256]; 
	int suffix = 0;

	// Generate the file name
	do {
		if (suffix == 0) {
			sprintf(filename, "GRCh38_mm2-fast_metrics_g%d_output.csv", group_counters);
		} else {
			sprintf(filename, "GRCh38_mm2-fast_metrics_g%d_output_%d.csv", group_counters, suffix);	// If exists, add an incremental suffix
		}
		suffix++;
	} while (access(filename, F_OK) == 0); // Check if the file exists

	FILE *metrics_file = fopen(filename, "w"); 
    if (metrics_file == NULL) {
        fprintf(stderr, "Error: The metrics file could not be opened for writing.\n");
        return NULL;
    }

	// Obtain and display the metrics
	uint64_t used_threads = 0;
	uint64_t index_accesses = 0;	// Number of index accesses (finals)
	uint64_t total_index_accesses = 0;	// Total number of index accesses (finals + range adjustments)

	// Range adjustments
	uint64_t total_accesses_w0_range_adjustments = 0;	// Total number of index accesses without range adjustments
	uint64_t total_accesses_w1_range_adjustments = 0;	// Total number of index accesses with 1 range adjustment
	uint64_t total_accesses_w2_range_adjustments = 0;	// Total number of index accesses with 2 range adjustments
	uint64_t total_accesses_w3_range_adjustments = 0;	// Total number of index accesses with 3 range adjustments
	uint64_t total_accesses_w4_range_adjustments = 0;	// Total number of index accesses with 4 range adjustments
	uint64_t total_accesses_w5_range_adjustments = 0;	// Total number of index accesses with 5 range adjustments
	uint64_t total_accesses_w6_range_adjustments = 0;	// Total number of index accesses with 6 range adjustments
	uint64_t total_accesses_w7_range_adjustments = 0;	// Total number of index accesses with 7 range adjustments
	uint64_t total_accesses_w8_range_adjustments = 0;	// Total number of index accesses with 8 range adjustments
	uint64_t total_accesses_wmore8_range_adjustments = 0;	// Total number of index accesses with more than 8 range adjustments

	// Matches
	uint64_t total_exact_matches = 0;
	uint64_t total_mm_matched = 0;
	uint64_t total_mm = 0;

	// Execution time
	uint64_t total_exec_time = 0;
	uint64_t avg_exec_time_seeding = 0;
	uint64_t total_exec_time_lookup = 0;
	uint64_t avg_exec_time_lookup = 0;

	// Profiling
	uint64_t num_cycles = 0;
	uint64_t num_instr = 0;
	uint64_t num_all_loads = 0;
	uint64_t num_all_stores = 0;
	uint64_t num_llc_references = 0;
	uint64_t num_llc_misses = 0;
	uint64_t num_cache_references = 0;
	uint64_t num_cache_misses = 0;
	uint64_t num_branch_instr = 0;
	uint64_t num_branch_misses = 0;
	uint64_t num_retired_branch_instr = 0;
	uint64_t num_mispredicted_branch_instr = 0;
	uint64_t num_stlb_miss_loads = 0;
	uint64_t num_stlb_miss_stores = 0;

	// Topdown
	TopdownCounters td_counters_acc;	// acc: accumulated
	td_counters_acc.cycles = 0;
	td_counters_acc.instructions = 0;
	td_counters_acc.cache_misses = 0;
	td_counters_acc.slots = 0;
	td_counters_acc.uops_retired = 0;
	td_counters_acc.backend_slots = 0;
	td_counters_acc.bad_spec_slots = 0;
	td_counters_acc.memory_slots = 0;
	// Topdown metrics
	TopdownMetrics td_metrics;
	td_metrics.backend_bound = 0;
	td_metrics.bad_spec = 0;
	td_metrics.retiring = 0;
	td_metrics.memory_bound = 0;
	td_metrics.frontend_bound = 0;
	td_metrics.core_bound = 0;

	// Iterate over the threads
	for (i=0; i<max_num_threads; i++) {
		if (accessed[i]){
			used_threads++;
			index_accesses += num_index_accesses[i];
			total_index_accesses += num_total_index_accesses[i];
			
			total_accesses_w0_range_adjustments += accesses_w0_range_adjustments[i];
			total_accesses_w1_range_adjustments += accesses_w1_range_adjustment[i];
			total_accesses_w2_range_adjustments += accesses_w2_range_adjustments[i];
			total_accesses_w3_range_adjustments += accesses_w3_range_adjustments[i];
			total_accesses_w4_range_adjustments += accesses_w4_range_adjustments[i];
			total_accesses_w5_range_adjustments += accesses_w5_range_adjustments[i];
			total_accesses_w6_range_adjustments += accesses_w6_range_adjustments[i];
			total_accesses_w7_range_adjustments += accesses_w7_range_adjustments[i];
			total_accesses_w8_range_adjustments += accesses_w8_range_adjustments[i];
			total_accesses_wmore8_range_adjustments += accesses_wmore8_range_adjustments[i];

			total_exact_matches += num_exact_matches[i];
			total_mm_matched += num_mm_matched[i];
			total_exec_time += exec_real_time_seeding[i];
			total_exec_time_lookup += exec_real_time_lookup[i];

			num_cycles += cycles[i];
			num_instr += instructions[i];
			num_all_loads += all_loads[i];
			num_all_stores += all_stores[i];
			num_llc_references += llc_references[i];
			num_llc_misses += llc_misses[i];
			num_cache_references += cache_references[i];
			num_cache_misses += cache_misses[i];
			num_branch_instr += branch_instructions[i];
			num_branch_misses += branch_misses[i];
			num_retired_branch_instr += retired_branch_instructions[i];
			num_mispredicted_branch_instr += mispredicted_branch_instructions[i];
			num_stlb_miss_loads += stlb_miss_loads[i];
			num_stlb_miss_stores += stlb_miss_stores[i];

			td_counters_acc.cycles += td_counters[i].cycles;
			td_counters_acc.instructions += td_counters[i].instructions;
			td_counters_acc.cache_misses += td_counters[i].cache_misses;
			td_counters_acc.slots += td_counters[i].slots;
			td_counters_acc.uops_retired += td_counters[i].uops_retired;
			td_counters_acc.backend_slots += td_counters[i].backend_slots;
			td_counters_acc.bad_spec_slots += td_counters[i].bad_spec_slots;
			td_counters_acc.memory_slots += td_counters[i].memory_slots;
		}
		total_mm += total_num_mm[i];
	}
	if(used_threads != 0){
		avg_exec_time_seeding = total_exec_time / used_threads;
		avg_exec_time_lookup = total_exec_time_lookup / used_threads;
	}

	// Calculate the topdown metrics
	td_metrics.backend_bound = ((double)td_counters_acc.backend_slots) / ((double)td_counters_acc.slots) * 100.0;
	td_metrics.bad_spec = ((double)td_counters_acc.bad_spec_slots) / ((double)td_counters_acc.slots) * 100.0;
	td_metrics.retiring = ((double)td_counters_acc.uops_retired) / ((double)td_counters_acc.slots) * 100.0;
	td_metrics.memory_bound = ((double)td_counters_acc.memory_slots) / ((double)td_counters_acc.slots) * 100.0;
	td_metrics.frontend_bound = 100.00 - (td_metrics.backend_bound + td_metrics.bad_spec + td_metrics.retiring);
	td_metrics.core_bound = td_metrics.backend_bound - td_metrics.memory_bound;

	// Display the metrics
	fprintf(metrics_file, "[M::%s] Metrics results:\n", __func__);
	fprintf(metrics_file, "Num_threads,%llu\n", max_num_threads);
	fprintf(metrics_file, "Used threads,%llu\n\n", used_threads);
	fprintf(metrics_file, "Number of final accesses to the index,%llu\n", index_accesses);
	fprintf(metrics_file, "Total number of accesses to the index,%llu\n\n", total_index_accesses);
	fprintf(metrics_file, "Total number of accesses without range adjustments,%llu\n", total_accesses_w0_range_adjustments);
	fprintf(metrics_file, "Total number of accesses with 1 range adjustment,%llu\n", total_accesses_w1_range_adjustments);
	fprintf(metrics_file, "Total number of accesses with 2 range adjustments,%llu\n", total_accesses_w2_range_adjustments);
	fprintf(metrics_file, "Total number of accesses with 3 range adjustments,%llu\n", total_accesses_w3_range_adjustments);
	fprintf(metrics_file, "Total number of accesses with 4 range adjustments,%llu\n", total_accesses_w4_range_adjustments);
	fprintf(metrics_file, "Total number of accesses with 5 range adjustments,%llu\n", total_accesses_w5_range_adjustments);
	fprintf(metrics_file, "Total number of accesses with 6 range adjustments,%llu\n", total_accesses_w6_range_adjustments);
	fprintf(metrics_file, "Total number of accesses with 7 range adjustments,%llu\n", total_accesses_w7_range_adjustments);
	fprintf(metrics_file, "Total number of accesses with 8 range adjustments,%llu\n", total_accesses_w8_range_adjustments);
	fprintf(metrics_file, "Total number of accesses with more than 8 range adjustments,%llu\n\n", total_accesses_wmore8_range_adjustments);
	fprintf(metrics_file, "Total number of exact matches,%llu\n", total_exact_matches);
	fprintf(metrics_file, "Total number of minimizers,%llu\n", total_mm);
	fprintf(metrics_file, "Total number of minimizers matched,%llu\n\n", total_mm_matched);
	fprintf(metrics_file, "Avg execution time seeding,%0.2f sec\n", avg_exec_time_seeding*1.0/proc_freq);	
	fprintf(metrics_file, "Avg execution time for seeds lookup,%0.2f sec\n", avg_exec_time_lookup*1.0/proc_freq);
	fprintf(metrics_file, "Total execution time mm2-fast,%0.2f sec\n\n", total_exec_time_mm2f*1.0/proc_freq);
	fprintf(metrics_file, "[M::%s] Profiling results:\n", __func__);
	fprintf(metrics_file, "Number of cycles seeds lookup,%llu\n", num_cycles);
	fprintf(metrics_file, "Number of instructions seeds lookup,%llu\n", num_instr);
	fprintf(metrics_file, "Loads in seeds lookup,%llu\n", num_all_loads);
	fprintf(metrics_file, "Stores in seeds lookup,%llu\n", num_all_stores);
	fprintf(metrics_file, "LLC references in seeds lookup,%llu\n", num_llc_references);
	fprintf(metrics_file, "LLC misses in seeds lookup,%llu\n", num_llc_misses);
	fprintf(metrics_file, "Cache references in seeds lookup,%llu\n", num_cache_references);
	fprintf(metrics_file, "Cache misses in seeds lookup,%llu\n", num_cache_misses);
	fprintf(metrics_file, "Branch instructions in seeds lookup,%llu\n", num_branch_instr);
	fprintf(metrics_file, "Branch misses in seeds lookup,%llu\n", num_branch_misses);
	fprintf(metrics_file, "Retired branch instructions,%llu\n", num_retired_branch_instr);
	fprintf(metrics_file, "Mispredicted branch instructions,%llu\n", num_mispredicted_branch_instr);
	fprintf(metrics_file, "STLB load misses in seeds lookup,%llu\n", num_stlb_miss_loads);
	fprintf(metrics_file, "STLB store misses in seeds lookup,%llu\n\n", num_stlb_miss_stores);

	fprintf(metrics_file, "IPC,%0.2f\n", num_instr*1.0/num_cycles);
	fprintf(metrics_file, "LLC miss rate,%0.2f\n", (num_llc_misses)*1.0/num_llc_references);
	fprintf(metrics_file, "Cache miss rate,%0.2f\n", (num_cache_misses)*1.0/num_cache_references);
	fprintf(metrics_file, "Misprediction rate,%0.2f\n", (num_branch_misses)*1.0/num_branch_instr);
	fprintf(metrics_file, "Retired misprediction rate,%0.2f\n", (num_mispredicted_branch_instr)*1.0/num_retired_branch_instr);

	fprintf(metrics_file, "[M::%s] Topdown counters:\n", __func__);
	fprintf(metrics_file, "Cycles,%llu\n", td_counters_acc.cycles);
	fprintf(metrics_file, "Instructions,%llu\n", td_counters_acc.instructions);
	fprintf(metrics_file, "Cache misses,%llu\n", td_counters_acc.cache_misses);
	fprintf(metrics_file, "Slots,%llu\n", td_counters_acc.slots);
	fprintf(metrics_file, "Uops retired,%llu\n", td_counters_acc.uops_retired);
	fprintf(metrics_file, "Backend slots,%llu\n", td_counters_acc.backend_slots);
	fprintf(metrics_file, "Bad spec slots,%llu\n", td_counters_acc.bad_spec_slots);
	fprintf(metrics_file, "Memory slots,%llu\n\n", td_counters_acc.memory_slots);
	fprintf(metrics_file, "Topdown metrics:\n");
	fprintf(metrics_file, "Useful work,%0.3f\n", td_metrics.retiring);
	fprintf(metrics_file, "Bad speculation,%0.3f\n", td_metrics.bad_spec);
	fprintf(metrics_file, "Frontend bound,%0.3f\n", td_metrics.frontend_bound);
	fprintf(metrics_file, "Backend bound,%0.3f\n", td_metrics.backend_bound);
	fprintf(metrics_file, "Memory bound,%0.3f\n", td_metrics.memory_bound);
	fprintf(metrics_file, "Core bound,%0.3f\n", td_metrics.core_bound);
	fprintf(metrics_file, "\n\n");
	
	if (mm_verbose >= 3) {
		fprintf(stderr, "[M::%s] Version: %s\n", __func__, MM_VERSION);
		fprintf(stderr, "[M::%s] CMD:", __func__);
		for (i = 0; i < argc; ++i)
			fprintf(stderr, " %s", argv[i]);
		fprintf(stderr, "\n[M::%s] Real time: %.3f sec; CPU: %.3f sec; Peak RSS: %.3f GB\n", __func__, realtime() - mm_realtime0, cputime(), peakrss() / 1024.0 / 1024.0 / 1024.0);
		fprintf(metrics_file, "\n[M::%s] Program statistics:\nReal time,%.3f sec\nCPU,%.3f sec\nPeak RSS,%.3f GB\n", __func__, realtime() - mm_realtime0, cputime(), peakrss() / 1024.0 / 1024.0 / 1024.0);
	}

	fprintf(stderr, "minimizer-lookup: %0.2f dp: %lld rmq: %lld rmq_t1: %lld rmq_t2: %lld rmq_t3: %lld rmq_t4: %lld alignment: %lld %lld\n", minimizer_lookup_time*1.0/proc_freq, dp_time, rmq_time, rmq_t1, rmq_t2, rmq_t3, rmq_t4, alignment_time, avg);
#ifdef LISA_HASH
	delete lh;
#endif
	if (group_counters != -1) perf_close();
	return 0;
}
