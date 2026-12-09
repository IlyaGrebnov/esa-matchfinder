/*--

This file is a part of esa-matchfinder, a library for efficient
Lempel-Ziv factorization using enhanced suffix array (ESA).

   Copyright (c) 2022-2026 Ilya Grebnov <ilya.grebnov@gmail.com>

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

Please see the file LICENSE for full copyright and license details.

--*/

#ifndef ESA_MATCHFINDER_H
#define ESA_MATCHFINDER_H 1

// The node width (bits of LCP) follows max_match_length - min_match_length + 1 and is chosen by
// esa_matchfinder_create; the three widths are always compiled:
//     6 bits: max_match_length - min_match_length + 1 up to 63, blocks up to 512 MiB (536870912 bytes)
//     8 bits: up to 255, blocks up to 256 MiB (268435456 bytes)
//    10 bits: up to 1023, blocks up to 128 MiB (134217728 bytes)
// min_match_length is at least 2 and max_match_length at least min_match_length; esa_matchfinder_create and esa_matchfinder_create_omp
// return NULL for any other parameters (a length range above 1023, or a block size above the chosen width's limit).
// A match's offset is never 0: the block's first position is not reported as a match's source.
// The find functions must be called at a position before the block's end (calls at or after it are not allowed).

#define ESA_MATCHFINDER_NO_ERROR            (0)
#define ESA_MATCHFINDER_BAD_PARAMETER       (-1)

#define ESA_MATCHFINDER_VERSION_MAJOR       1
#define ESA_MATCHFINDER_VERSION_MINOR       3
#define ESA_MATCHFINDER_VERSION_PATCH       0
#define ESA_MATCHFINDER_VERSION_STRING      "1.3.0"

#if defined(ESA_MATCHFINDER_OPENMP) && !defined(LIBSAIS_OPENMP)
    #error "ESA_MATCHFINDER_OPENMP requires LIBSAIS_OPENMP to be defined. Please define LIBSAIS_OPENMP and enable OpenMP support for libsais."
#endif

#ifdef __cplusplus
extern "C" {
#endif

    #include <stdint.h>

    typedef struct ESA_MATCHFINDER_MATCH
    {
        int32_t     length;
        int32_t     offset;
    } ESA_MATCHFINDER_MATCH;

    /**
    * Creates the enhanced suffix array (ESA) based match-finder for Lempel-Ziv factorization.
    * @param max_block_size The maximum block size to support (rounded up to a multiple of 128; at most the block limit of the width the match lengths choose: see above).
    * @param min_match_length The minimum match length to find (at least 2).
    * @param max_match_length The maximum match length to find (at least min_match_length; max_match_length - min_match_length + 1 at most 1023).
    * @return The enhanced suffix array (ESA) based match-finder, NULL otherwise.
    */
    void * esa_matchfinder_create(int32_t max_block_size, int32_t min_match_length, int32_t max_match_length);

#if defined(ESA_MATCHFINDER_OPENMP)
    /**
    * Creates the enhanced suffix array (ESA) based match-finder for Lempel-Ziv factorization with multi-threaded optimization using OpenMP.
    * @param max_block_size The maximum block size to support (rounded up to a multiple of 128; at most the block limit of the width the match lengths choose: see above).
    * @param min_match_length The minimum match length to find (at least 2).
    * @param max_match_length The maximum match length to find (at least min_match_length; max_match_length - min_match_length + 1 at most 1023).
    * @param num_threads The number of OpenMP threads to use (can be 0 for default number of OpenMP threads; above 256 is taken as 256).
    * @return The enhanced suffix array (ESA) based match-finder, NULL otherwise.
    */
    void * esa_matchfinder_create_omp(int32_t max_block_size, int32_t min_match_length, int32_t max_match_length, int32_t num_threads);
#endif

    /**
    * Destroys the match-finder and frees previously allocated memory.
    * @param mf The enhanced suffix array (ESA) based match-finder.
    */
    void esa_matchfinder_destroy(void * mf);

    /**
    * Parses the input block by building enhanced suffix array (ESA) to speed up subsequent match-finding operations.
    * @param mf The enhanced suffix array (ESA) based match-finder.
    * @param block The input block to parse.
    * @param block_size The size of input block to parse.
    * @return 0 if no error occurred, -1 or -2 otherwise.
    */
    int32_t esa_matchfinder_parse(void * mf, const uint8_t * block, int32_t block_size);

    /**
    * Gets the current match-finder position.
    * @param mf The enhanced suffix array (ESA) based match-finder.
    * @return The current match-finder position (-1 before the first parse).
    */
    int32_t esa_matchfinder_get_position(void * mf);

    /**
    * Rewinds the match-finder forward or backward to the specified position.
    * Every position before the specified position is indexed afterwards, including positions skipped by esa_matchfinder_skip.
    * @param mf The enhanced suffix array (ESA) based match-finder.
    * @param position The match-finder position to rewind to.
    * @return 0 if no error occurred, -1 otherwise.
    */
    int32_t esa_matchfinder_rewind(void * mf, int32_t position);

    /**
    * Finds all distance-optimal matches at the current position of the match-finder, and then advances the position by one byte.
    * The recorded matches will be sorted by strictly decreasing length and strictly increasing offset from the beginning of the block.
    * @param mf The enhanced suffix array (ESA) based match-finder.
    * @param matches The output array to record the matches (array must hold max_match_length - min_match_length + 2 entries: at most max_match_length - min_match_length + 1 matches are recorded, and one entry past the last may be written).
    * @return The pointer to the end of recorded matches array (if no matches were found, this will be the same as matches).
    */
    ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches(void * mf, ESA_MATCHFINDER_MATCH * matches);

    /**
    * Finds all distance-optimal matches within a specified sliding window at the current position of the match-finder, and then advances the position by one byte.
    * The recorded matches will be sorted by strictly decreasing length and strictly increasing offset from the beginning of the block.
    * @param mf The enhanced suffix array (ESA) based match-finder.
    * @param matches The output array to record the matches (array must hold max_match_length - min_match_length + 2 entries: at most max_match_length - min_match_length + 1 matches are recorded, and one entry past the last may be written).
    * @param window_size The window: matches at a distance below window_size are reported (distance == window_size is not); 0 reports none and a negative value means no limit.
    * @return The pointer to the end of recorded matches array (if no matches were found, this will be the same as matches).
    */
    ESA_MATCHFINDER_MATCH * esa_matchfinder_find_all_matches_in_window(void * mf, ESA_MATCHFINDER_MATCH * matches, int32_t window_size);

    /**
    * Finds the best match at the current position of the match-finder, and then advances the position by one byte.
    * @param mf The enhanced suffix array (ESA) based match-finder.
    * @return The best match found (match of zero length and zero offset is returned if no matches were found).
    */
    ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match(void * mf);

    /**
    * Finds the best match within a specified sliding window at the current position of the match-finder, and then advances the position by one byte.
    * @param mf The enhanced suffix array (ESA) based match-finder.
    * @param window_size The window: a match at a distance below window_size is reported (distance == window_size is not); 0 reports none and a negative value means no limit.
    * @return The best match found (match of zero length and zero offset is returned if no matches were found).
    */
    ESA_MATCHFINDER_MATCH esa_matchfinder_find_best_match_in_window(void * mf, int32_t window_size);

    /**
    * Advances the match-finder position forward by the specified number of bytes without recording matches.
    * @param mf The enhanced suffix array (ESA) based match-finder.
    * @param count The number of bytes to advance (count must be >= 0 and the position must not pass the block's end).
    */
    void esa_matchfinder_advance(void * mf, int32_t count);

    /**
    * Skips the match-finder position forward by the specified number of bytes without indexing the skipped positions; found matches
    * never start at a skipped position (they remain real occurrences, but not always the nearest ones).
    * @param mf The enhanced suffix array (ESA) based match-finder.
    * @param count The number of bytes to skip (nothing is done if count is less or equal to zero).
    */
    void esa_matchfinder_skip(void * mf, int32_t count);

#ifdef __cplusplus
}
#endif

#endif
