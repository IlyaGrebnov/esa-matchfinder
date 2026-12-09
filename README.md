# The esa-matchfinder

The esa-matchfinder is a C99 library for efficient Lempel-Ziv factorization using enhanced suffix array (ESA).

Copyright (c) 2022-2026 Ilya Grebnov <ilya.grebnov@gmail.com>

> * The esa-matchfinder is block based algorithm with maximum supported block size of 512 megabytes finding matches in range of 2..64 bytes using 12x bytes of extra memory. Larger match finding ranges are selected at run time, but with reduction in maximum supported block size: 256 megabytes for matches in range of 2..256 bytes and 128 megabytes for matches in range of 2..1024 bytes.
> * The esa-matchfinder does not employ any heuristics or search depth limitations and always finds distance optimal matches even on highly repetitive sources. The only exception is matches at beginning at the block; due to implementation details the esa-matchfinder can not find any matches with offset 0.
> * The esa-matchfinder is fast in best, average and worst cases (see [Benchmarks](#benchmarks) below). But the esa-matchfinder is sensitive to fast memory and software prefetching and might not be suitable for some CPU architectures. The esa-matchfinder might also be suboptimal on specific data types (some DNA sequences in particular), so please benchmark yourself.
> * The esa-matchfinder works with compilers from Microsoft and GNU, but I recommend Clang for best performance. Additionally, the esa-matchfinder is designed for 64-bit systems and will work suboptimally on 32-bit system.

## Algorithm 
> The esa-matchfinder uses methodology of bottom-up traversal of the Longest Common Prefix (LCP) interval tree written in 2014-2015 by Eric Biggers <ebiggers3@gmail.com> and dedicated to the public domain worldwide.

The esa-matchfinder finds all distance optimal matches (between min_match_length and max_match_length inclusive) for every position of the input block using following algorithm:

1. Suffix (SA) and longest common prefix (LCP) arrays are constructed for the input block. Next, interval tree is constructed on top of SA and LCP arrays.
> * The data structure consisting of SA and LCP is often referred as enhanced suffix array (ESA). Hence the name of the match finder.

2. Each interval is a maximum range (could not be further extended to the left or right) of suffixes in SA with common prefix of certain length (LCP). This intervals represent internal nodes of suffix tree.
3. Using interval tree we can now traverse up or down to either wider interval with smaller common prefix or narrower intervals with larger common prefixes.
4. For purpose of Lempel-Ziv factorization we only need to support bottom-up traversal, so during interval tree construction we only need to capture link to parent interval and length of interval's common prefix.
5. LCP array is also pruned by min_match_length and max_match_length to reduce size and depth of interval tree.
6. Additionally, for each position of input block we capture link to a leaf interval corresponding to that position, so we can start bottom-up traversal during factorization phase.
7. SA, LCP and interval tree construction is done during input block parsing phase in linear time with optional multi-threaded optimization using OpenMP.
8. LZ factorization phase is done from left to right by bottom-up traversal of interval tree for each position from input block by reading and updating each corresponding interval with latest offset.

## License
The esa-matchfinder released under the [Apache License Version 2.0](LICENSE "Apache license") and is considered suitable for production use. However, no warranty or fitness for a particular purpose is expressed or implied.

## Changes
* December 9, 2026 (1.3.0)
  * Updated libsais to v2.12.3.
  * Improved performance of input block parsing and match finding.
  * Match finding range is now selected at run time (up to 1024 bytes); ESA_MATCHFINDER_MATCH_BITS, ESA_MATCHFINDER_MAX_BLOCK_SIZE, ESA_MATCHFINDER_MIN_MATCH_LENGTH and ESA_MATCHFINDER_MAX_MATCH_LENGTH definitions were removed.
  * New API esa_matchfinder_skip to advance the position without indexing the skipped positions.
  * Fixed esa_matchfinder_find_all_matches_in_window returning matches outside the window.
  * Fixed a data race in the multi-threaded construction of the interval tree.
  * Fixed byte order detection and suffix array conversion on big-endian targets.
  * Fixed out-of-bounds writes with maximum block sizes above 357,913,728 in 32-bit builds.
  * Fixed compilation with MSVC for ARM64EC targets.
  * Resolved undefined behavior (prefetch address computation, signed overflow, unaligned stores) and compiler warnings under -Wconversion.
* September 1, 2025 (1.2.2)
  * Updated libsais to v2.10.4.
  * Tuned prefetch distance for improved throughput.
* February 6, 2025 (1.2.1)
  * Resolved strict aliasing violation resulted in invalid code generation by Intel compiler.
* December 2, 2023 (1.2.0)
  * Small performance optimization for esa_matchfinder_advance API.
* November 30, 2023 (1.1.0)
  * New API to find matches within specified sliding window.
* June 19, 2022 (1.0.1)
  * Improved cache coherence for ARMv8 architecture.
* June 12, 2022 (1.0.0)
  * Initial public release of the esa-matchfinder.

## Example of usage (See [esa_matchfinder.h](esa_matchfinder.h) for complete APIs list)
```c
#include "esa_matchfinder.h"

long long multi_pass_optimal_parse(const unsigned char * buffer, int size)
{
    long long total_matches = 0;

    void * mf = esa_matchfinder_create(size, /*min_match_length*/ 2, /*max_match_length*/ 64);
    if (mf != NULL && esa_matchfinder_parse(mf, buffer, size) == ESA_MATCHFINDER_NO_ERROR)
    {
        for (int pass = 0; pass < 2; pass += 1)
        {
            ESA_MATCHFINDER_MATCH matches[/*max_match_length - min_match_length + 2*/ 64];

            esa_matchfinder_rewind(mf, /*position*/ 0);

            for (int position = 0; position < size; position += 1)
            {
                total_matches += esa_matchfinder_find_all_matches(mf, matches) - matches;
            }
        }
    }

    esa_matchfinder_destroy(mf);

    return total_matches;
}
```

---

# Benchmarks #
  
## Methodology ##
  * Input files were capped at 510MB
  * For all match finders maximum match length was set to 64 bytes
  * Optimality is defined as percentage of optimal matches (the longest length at its nearest occurrence) found across all possible matches
  * The timings are the median of 7 runs measuring single-threaded performance in *optimal* parsing mode; every run is preceded by a 250 ms pause
  * LZMA match finders were set up as LZMA's encoder configures them for a match length of 64: HC5 with cut value 24, BT4 with cut value 48
  * LZMA dictionary size was set to the size of the input file
  * The benchmark process was pinned to logical processors 0-15 (the eight cores that share the 96MB L3 cache)

## Specification ##
  * OS: Windows 11 Pro 26H2 (64-bit)
  * CPU: AMD Ryzen 9 9950X3D (16C / 32T, 128MB L3 cache, PBO +200Mhz, CO -10 all-core)
  * RAM: 2 x 48 GB DDR5-6000 (28-36-36-60)
  * Compiler: clang 19.1.5 '-std=c++20 -O3 -march=znver5 -fopenmp -DLIBSAIS_OPENMP -DESA_MATCHFINDER_OPENMP -DNDEBUG'

### Silesia Corpus ###

| file | size | esa-matchfinder v1.3.0 | optimality | LZMA HC5 v26.06 | optimality | LZMA BT4 v26.06 | optimality |
|:----:|:----:|:----------------------:|:----------:|:---------------:|:----------:|:---------------:|:----------:|
| dickens | 10192446 | **0.306 sec (33.26 MB/s)** | 100.00% | 1.458 sec (6.99 MB/s) | 53.04% | 1.542 sec (6.61 MB/s) | 99.87% |
| mozilla | 51220480 | **1.405 sec (36.46 MB/s)** | 100.00% | 5.013 sec (10.22 MB/s) | 55.15% | 5.589 sec (9.16 MB/s) | 83.45% |
| mr | 9970564 | **0.234 sec (42.54 MB/s)** | 100.00% | 0.835 sec (11.94 MB/s) | 61.73% | 0.901 sec (11.06 MB/s) | 95.94% |
| nci | 33553445 | **1.491 sec (22.51 MB/s)** | 100.00% | 2.849 sec (11.78 MB/s) | 18.10% | 3.769 sec (8.90 MB/s) | 79.62% |
| ooffice | 6152192 | **0.144 sec (42.58 MB/s)** | 100.00% | 0.351 sec (17.54 MB/s) | 65.66% | 0.407 sec (15.10 MB/s) | 84.55% |
| osdb | 10085684 | **0.234 sec (43.13 MB/s)** | 100.00% | 0.852 sec (11.84 MB/s) | 35.33% | 0.953 sec (10.59 MB/s) | 85.84% |
| reymont | 6627202 | **0.211 sec (31.35 MB/s)** | 100.00% | 0.741 sec (8.95 MB/s) | 34.78% | 0.975 sec (6.80 MB/s) | 99.56% |
| samba | 21606400 | **0.625 sec (34.56 MB/s)** | 100.00% | 1.604 sec (13.47 MB/s) | 66.48% | 1.760 sec (12.28 MB/s) | 86.67% |
| sao | 7251944 | **0.152 sec (47.79 MB/s)** | 100.00% | 0.460 sec (15.78 MB/s) | 36.61% | 0.453 sec (16.01 MB/s) | 51.66% |
| webster | 41458703 | **1.659 sec (24.99 MB/s)** | 100.00% | 6.166 sec (6.72 MB/s) | 45.66% | 7.808 sec (5.31 MB/s) | 98.04% |
| x-ray | 8474240 | **0.171 sec (49.63 MB/s)** | 100.00% | 0.535 sec (15.83 MB/s) | 71.65% | 0.439 sec (19.28 MB/s) | 95.25% |
| xml | 5345280 | **0.127 sec (41.96 MB/s)** | 100.00% | 0.382 sec (13.98 MB/s) | 59.04% | 0.428 sec (12.49 MB/s) | 99.00% |

### Large Canterbury Corpus ###

| file | size | esa-matchfinder v1.3.0 | optimality | LZMA HC5 v26.06 | optimality | LZMA BT4 v26.06 | optimality |
|:----:|:----:|:----------------------:|:----------:|:---------------:|:----------:|:---------------:|:----------:|
| bible.txt | 4047392 | **0.119 sec (33.92 MB/s)** | 100.00% | 0.447 sec (9.05 MB/s) | 58.85% | 0.492 sec (8.22 MB/s) | 99.92% |
| E.coli | 4638690 | **0.156 sec (29.71 MB/s)** | 100.00% | 0.539 sec (8.60 MB/s) | 5.94% | 0.920 sec (5.04 MB/s) | 100.00% |
| world192.txt | 2473400 | **0.070 sec (35.55 MB/s)** | 100.00% | 0.218 sec (11.33 MB/s) | 66.32% | 0.234 sec (10.57 MB/s) | 99.18% |

### Manzini Corpus ###

| file | size | esa-matchfinder v1.3.0 | optimality | LZMA HC5 v26.06 | optimality | LZMA BT4 v26.06 | optimality |
|:----:|:----:|:----------------------:|:----------:|:---------------:|:----------:|:---------------:|:----------:|
| chr22.dna | 34553758 | **1.817 sec (19.02 MB/s)** | 100.00% | 3.977 sec (8.69 MB/s) | 5.53% | 10.989 sec (3.14 MB/s) | 99.97% |
| etext99 | 105277340 | **4.671 sec (22.54 MB/s)** | 100.00% | 21.094 sec (4.99 MB/s) | 34.63% | 31.131 sec (3.38 MB/s) | 99.61% |
| gcc-3.0.tar | 86630400 | **3.200 sec (27.07 MB/s)** | 100.00% | 9.623 sec (9.00 MB/s) | 63.31% | 11.193 sec (7.74 MB/s) | 96.51% |
| howto | 39422105 | **1.411 sec (27.94 MB/s)** | 100.00% | 5.537 sec (7.12 MB/s) | 53.47% | 6.194 sec (6.36 MB/s) | 96.09% |
| jdk13c | 69728899 | **2.524 sec (27.63 MB/s)** | 100.00% | 5.310 sec (13.13 MB/s) | 62.87% | 6.320 sec (11.03 MB/s) | 94.91% |
| linux-2.4.5.tar | 116254720 | **4.549 sec (25.55 MB/s)** | 100.00% | 15.724 sec (7.39 MB/s) | 61.77% | 18.041 sec (6.44 MB/s) | 95.91% |
| rctail96 | 114711151 | **4.349 sec (26.37 MB/s)** | 100.00% | 14.258 sec (8.05 MB/s) | 59.28% | 17.107 sec (6.71 MB/s) | 99.03% |
| rfc | 116421901 | **5.540 sec (21.01 MB/s)** | 100.00% | 16.325 sec (7.13 MB/s) | 40.14% | 23.055 sec (5.05 MB/s) | 90.83% |
| sprot34.dat | 109617186 | **4.560 sec (24.04 MB/s)** | 100.00% | 18.830 sec (5.82 MB/s) | 64.32% | 18.508 sec (5.92 MB/s) | 96.03% |
| w3c2 | 104201579 | **3.775 sec (27.60 MB/s)** | 100.00% | 8.635 sec (12.07 MB/s) | 67.46% | 9.236 sec (11.28 MB/s) | 94.55% |

### Large Text Compression Benchmark Corpus ###

| file | size | esa-matchfinder v1.3.0 | optimality | LZMA HC5 v26.06 | optimality | LZMA BT4 v26.06 | optimality |
|:----:|:----:|:----------------------:|:----------:|:---------------:|:----------:|:---------------:|:----------:|
| enwik8 | 100000000 | **4.134 sec (24.19 MB/s)** | 100.00% | 21.341 sec (4.69 MB/s) | 41.52% | 27.502 sec (3.64 MB/s) | 98.34% |
| enwik9 | 534773760 | **27.909 sec (19.16 MB/s)** | 100.00% | 143.184 sec (3.73 MB/s) | 30.93% | 193.315 sec (2.77 MB/s) | 95.85% |

### The Gauntlet Corpus ###

| file | size | esa-matchfinder v1.3.0 | optimality | LZMA HC5 v26.06 | optimality | LZMA BT4 v26.06 | optimality |
|:----:|:----:|:----------------------:|:----------:|:---------------:|:----------:|:---------------:|:----------:|
| abac | 200000 | 0.008 sec (23.77 MB/s) | 100.00% | **0.003 sec (61.72 MB/s)** | 100.00% | 0.006 sec (34.78 MB/s) | 100.00% |
| abba | 10500596 | **0.345 sec (30.40 MB/s)** | 100.00% | 1.674 sec (6.27 MB/s) | 0.02% | 1.861 sec (5.64 MB/s) | 100.00% |
| book1x20 | 15375420 | **0.349 sec (44.09 MB/s)** | 100.00% | 1.797 sec (8.56 MB/s) | 50.47% | 1.936 sec (7.94 MB/s) | 99.89% |
| fib_s14930352 | 14930352 | **0.294 sec (50.70 MB/s)** | 100.00% | 0.663 sec (22.52 MB/s) | 97.99% | 0.479 sec (31.15 MB/s) | 100.00% |
| fss10 | 12078908 | **0.242 sec (49.97 MB/s)** | 100.00% | 0.581 sec (20.79 MB/s) | 86.34% | 0.396 sec (30.47 MB/s) | 100.00% |
| fss9 | 2851443 | **0.057 sec (50.39 MB/s)** | 100.00% | 0.139 sec (20.59 MB/s) | 86.34% | 0.093 sec (30.58 MB/s) | 100.00% |
| houston | 3839141 | 0.113 sec (33.97 MB/s) | 100.00% | **0.072 sec (53.37 MB/s)** | 97.64% | 0.105 sec (36.44 MB/s) | 100.00% |
| paper5x80 | 956322 | **0.019 sec (49.38 MB/s)** | 100.00% | 0.038 sec (25.27 MB/s) | 96.15% | 0.045 sec (21.21 MB/s) | 99.94% |
| test1 | 2097152 | 0.042 sec (50.24 MB/s) | 100.00% | **0.040 sec (53.04 MB/s)** | 100.00% | 0.066 sec (31.93 MB/s) | 100.00% |
| test2 | 2097152 | 0.042 sec (49.96 MB/s) | 100.00% | **0.039 sec (54.08 MB/s)** | 100.00% | 0.066 sec (31.77 MB/s) | 100.00% |
| test3 | 2097088 | **0.028 sec (75.20 MB/s)** | 100.00% | 0.052 sec (40.38 MB/s) | 100.00% | 0.053 sec (39.21 MB/s) | 100.00% |

### Pizza & Chilli Corpus ###

| file | size | esa-matchfinder v1.3.0 | optimality | LZMA HC5 v26.06 | optimality | LZMA BT4 v26.06 | optimality |
|:----:|:----:|:----------------------:|:----------:|:---------------:|:----------:|:---------------:|:----------:|
| dblp.xml | 296135874 | **12.946 sec (22.87 MB/s)** | 100.00% | 44.545 sec (6.65 MB/s) | 48.64% | 50.845 sec (5.82 MB/s) | 98.55% |
| dna | 403927746 | **34.402 sec (11.74 MB/s)** | 100.00% | 47.353 sec (8.53 MB/s) | 0.74% | 271.401 sec (1.49 MB/s) | 99.77% |
| english.1024MB | 534773760 | **29.698 sec (18.01 MB/s)** | 100.00% | 136.274 sec (3.92 MB/s) | 22.48% | 236.850 sec (2.26 MB/s) | 99.70% |
| pitches | 55832855 | **1.728 sec (32.31 MB/s)** | 100.00% | 6.043 sec (9.24 MB/s) | 74.30% | 6.756 sec (8.26 MB/s) | 95.88% |
| proteins | 534773760 | **27.377 sec (19.53 MB/s)** | 100.00% | 340.426 sec (1.57 MB/s) | 69.93% | 234.623 sec (2.28 MB/s) | 99.96% |
| sources | 210866607 | **9.022 sec (23.37 MB/s)** | 100.00% | 33.275 sec (6.34 MB/s) | 59.31% | 39.502 sec (5.34 MB/s) | 96.06% |

### Pizza & Chilli Repetitive Corpus ###

| file | size | esa-matchfinder v1.3.0 | optimality | LZMA HC5 v26.06 | optimality | LZMA BT4 v26.06 | optimality |
|:----:|:----:|:----------------------:|:----------:|:---------------:|:----------:|:---------------:|:----------:|
| cere | 461286644 | **22.351 sec (20.64 MB/s)** | 100.00% | 50.071 sec (9.21 MB/s) | 7.42% | 147.818 sec (3.12 MB/s) | 99.83% |
| coreutils | 205281778 | **7.493 sec (27.40 MB/s)** | 100.00% | 21.680 sec (9.47 MB/s) | 41.89% | 25.053 sec (8.19 MB/s) | 91.42% |
| einstein.de.txt | 92758441 | **2.325 sec (39.89 MB/s)** | 100.00% | 4.929 sec (18.82 MB/s) | 87.24% | 5.861 sec (15.83 MB/s) | 97.97% |
| einstein.en.txt | 467626544 | **15.225 sec (30.72 MB/s)** | 100.00% | 27.138 sec (17.23 MB/s) | 83.75% | 31.592 sec (14.80 MB/s) | 99.46% |
| Escherichia_Coli | 112689515 | **5.430 sec (20.75 MB/s)** | 100.00% | 13.120 sec (8.59 MB/s) | 0.49% | 35.933 sec (3.14 MB/s) | 100.00% |
| influenza | 154808555 | 19.010 sec (8.14 MB/s) | 100.00% | **14.611 sec (10.60 MB/s)** | 50.39% | 18.285 sec (8.47 MB/s) | 100.00% |
| kernel | 257961616 | **8.997 sec (28.67 MB/s)** | 100.00% | 29.682 sec (8.69 MB/s) | 35.03% | 34.487 sec (7.48 MB/s) | 96.22% |
| para | 429265758 | **21.964 sec (19.54 MB/s)** | 100.00% | 48.139 sec (8.92 MB/s) | 4.09% | 148.302 sec (2.89 MB/s) | 99.71% |
| world_leaders | 46968181 | **2.056 sec (22.84 MB/s)** | 100.00% | 2.633 sec (17.84 MB/s) | 43.55% | 4.224 sec (11.12 MB/s) | 68.72% |
| dblp.xml.00001.1 | 104857600 | **5.656 sec (18.54 MB/s)** | 100.00% | 8.926 sec (11.75 MB/s) | 36.19% | 10.263 sec (10.22 MB/s) | 98.59% |
| dblp.xml.00001.2 | 104857600 | **5.856 sec (17.91 MB/s)** | 100.00% | 8.944 sec (11.72 MB/s) | 35.96% | 10.336 sec (10.15 MB/s) | 98.69% |
| dblp.xml.0001.1 | 104857600 | **6.714 sec (15.62 MB/s)** | 100.00% | 8.994 sec (11.66 MB/s) | 36.25% | 10.289 sec (10.19 MB/s) | 98.61% |
| dblp.xml.0001.2 | 104857600 | **7.293 sec (14.38 MB/s)** | 100.00% | 9.106 sec (11.51 MB/s) | 34.62% | 10.866 sec (9.65 MB/s) | 98.83% |
| dna.001.1 | 104857600 | **6.186 sec (16.95 MB/s)** | 100.00% | 12.193 sec (8.60 MB/s) | 0.36% | 22.246 sec (4.71 MB/s) | 99.99% |
| english.001.2 | 104857600 | **5.506 sec (19.05 MB/s)** | 100.00% | 12.354 sec (8.49 MB/s) | 55.14% | 13.313 sec (7.88 MB/s) | 99.68% |
| proteins.001.1 | 104857600 | 6.192 sec (16.94 MB/s) | 100.00% | **5.648 sec (18.57 MB/s)** | 97.66% | 7.396 sec (14.18 MB/s) | 100.00% |
| sources.001.2 | 104857600 | **5.194 sec (20.19 MB/s)** | 100.00% | 9.053 sec (11.58 MB/s) | 54.33% | 10.563 sec (9.93 MB/s) | 98.59% |
| fib41 | 267914296 | **8.038 sec (33.33 MB/s)** | 100.00% | 11.812 sec (22.68 MB/s) | 97.99% | 8.589 sec (31.19 MB/s) | 100.00% |
| rs.13 | 216747218 | **5.832 sec (37.16 MB/s)** | 100.00% | 10.402 sec (20.84 MB/s) | 86.34% | 7.034 sec (30.81 MB/s) | 100.00% |
| tm29 | 268435456 | 22.156 sec (12.12 MB/s) | 100.00% | 15.254 sec (17.60 MB/s) | 100.00% | **9.481 sec (28.31 MB/s)** | 100.00% |
