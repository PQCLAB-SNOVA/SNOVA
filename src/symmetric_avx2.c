// SPDX-License-Identifier: MIT

/**
 * Symmetric primitives used by SNOVA, specialized for snova_avx2.c and snova_gfni.c
 *
 * Contains a SHAKE implementation and the vectorized SNOVA-SHAKE public key expander. Only the functions used by
 * snova_avx2.c and snova_gfni.c are implemented; the incremental snova_pk_expander_* API is not.
 *
 * AVX2 is required, so the expander always uses the 4-way (AVX2) or 8-way (AVX-512) Keccak.
 * The expander builds the Keccak states directly, without an intermediate memcpy, and transposes the interleaved
 * states straight into the output buffer.
 *
 * The output must equal that of snova_pk_expand in symmetric.c, which can be verified by generating the KAT files.
 *
 * Copyright (c) 2026 SNOVA TEAM
 */

#include "symmetric.h"

#include <immintrin.h>
#include <stdalign.h>
#include <string.h>

#include "snova.h"

#if !defined(__AVX2__)
#error "symmetric_avx2.c requires AVX2"
#endif

#if defined(__clang__)
__attribute__((optnone))
#elif defined(__GNUC__) && __GNUC__ > 4
__attribute__((optimize("O0")))
#endif
void snova_secure_clear(void *ptr, size_t len) {
#if defined(__GNUC__)
	memset(ptr, 0, len);
#else
	// Other compilers may remove a memset of memory that is not used afterwards
	volatile uint8_t *p = (volatile uint8_t *)ptr;
	for (size_t i = 0; i < len; i++) {
		p[i] = 0;
	}
#endif
}

#include "keccak_opt64.h"

#define SHAKE128_RATE 168
#define SHAKE256_RATE 136

void shake128_init(shake_t *instance) {
	memset(instance, 0, sizeof(shake_t));
	instance->state[26] = SHAKE128_RATE;
}

void shake256_init(shake_t *instance) {
	memset(instance, 0, sizeof(shake_t));
	instance->state[26] = SHAKE256_RATE;
}

/**
 * Same as keccak_inc_absorb and keccak_inc_squeeze, using that the state is stored little-endian on x86. Here s[25] is the number
 * of absorbed bytes that have not been permuted, or the number of bytes that have not been squeezed.
 */
static inline void xor_bytes(uint8_t *dst, const uint8_t *src, size_t len) {
	for (size_t i = 0; i < len; i++) {
		dst[i] ^= src[i];
	}
}

static inline void fast_absorb(uint64_t *s, uint32_t r, const uint8_t *m, size_t mlen) {
	uint8_t *bytes = (uint8_t *)s;
	size_t pos = (size_t)s[25];

	while (mlen + pos >= r) {
		xor_bytes(bytes + pos, m, r - pos);
		mlen -= r - pos;
		m += r - pos;
		pos = 0;
		KeccakF1600_StatePermute(s);
	}
	xor_bytes(bytes + pos, m, mlen);
	s[25] = pos + mlen;
}

static inline void fast_squeeze(uint8_t *h, size_t outlen, uint64_t *s, uint32_t r) {
	const uint8_t *bytes = (const uint8_t *)s;
	size_t len = outlen < s[25] ? outlen : (size_t)s[25];

	memcpy(h, bytes + r - s[25], len);
	h += len;
	outlen -= len;
	s[25] -= len;

	while (outlen > 0) {
		KeccakF1600_StatePermute(s);
		len = outlen < r ? outlen : r;
		memcpy(h, bytes, len);
		h += len;
		outlen -= len;
		s[25] = r - len;
	}
}

void shake_absorb(shake_t *instance, const uint8_t *in, size_t inlen) {
	fast_absorb(instance->state, (uint32_t)instance->state[26], in, inlen);
}

void shake_finalize(shake_t *instance) {
	keccak_inc_finalize(instance->state, (uint32_t)instance->state[26], 0x1F);
}

void shake_squeeze(uint8_t *out, size_t outlen, shake_t *instance) {
	fast_squeeze(out, outlen, instance->state, (uint32_t)instance->state[26]);
}

void shake256(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen) {
	uint64_t state[26] = {0};
	fast_absorb(state, SHAKE256_RATE, in, inlen);
	keccak_inc_finalize(state, SHAKE256_RATE, 0x1F);
	fast_squeeze(out, outlen, state, SHAKE256_RATE);
}

/**
 * SNOVA public key expander
 */

#if defined(AESCTR) && defined(__VAES__) && defined(__AES__) && !defined(USE_OPENSSL)

/**
 * AES-128-CTR with VAES, two blocks per instruction. The output is the key stream for a zero IV, where the counter is the
 * big-endian 64-bit integer in the last 8 bytes of the block. This is the same as AES128_CTR in aes.c.
 */
#define AES_KEY_STEP(prev, rcon)                                                                                   \
	_mm_xor_si128(                                                                                                 \
	    _mm_xor_si128(_mm_xor_si128(prev, _mm_slli_si128(prev, 4)),                                               \
	                  _mm_xor_si128(_mm_slli_si128(prev, 8), _mm_slli_si128(prev, 12))),                          \
	    _mm_shuffle_epi32(_mm_aeskeygenassist_si128(prev, rcon), 0xff))

#define AES_BLOCKS 16
#define AES_VECS (AES_BLOCKS / 2)

void snova_pk_expand(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen) {
	__m128i rk[11];
	__m256i rk2[11];
	(void)inlen;

	rk[0] = _mm_loadu_si128((const __m128i *)in);
	rk[1] = AES_KEY_STEP(rk[0], 0x01);
	rk[2] = AES_KEY_STEP(rk[1], 0x02);
	rk[3] = AES_KEY_STEP(rk[2], 0x04);
	rk[4] = AES_KEY_STEP(rk[3], 0x08);
	rk[5] = AES_KEY_STEP(rk[4], 0x10);
	rk[6] = AES_KEY_STEP(rk[5], 0x20);
	rk[7] = AES_KEY_STEP(rk[6], 0x40);
	rk[8] = AES_KEY_STEP(rk[7], 0x80);
	rk[9] = AES_KEY_STEP(rk[8], 0x1b);
	rk[10] = AES_KEY_STEP(rk[9], 0x36);
	for (int i = 0; i < 11; i++) {
		rk2[i] = _mm256_broadcastsi128_si256(rk[i]);
	}

	// Little-endian counters in the high qword of each lane, converted to big-endian by the shuffle
	const __m256i bswap = _mm256_broadcastsi128_si256(_mm_setr_epi8(0, 1, 2, 3, 4, 5, 6, 7, 15, 14, 13, 12, 11, 10, 9, 8));
	const __m256i step = _mm256_set_epi64x(2, 0, 2, 0);
	__m256i ctr = _mm256_set_epi64x(1, 0, 0, 0);
	alignas(32) uint8_t tail[32 * AES_VECS];

	while (outlen > 0) {
		__m256i x[AES_VECS];
		for (int i = 0; i < AES_VECS; i++) {
			x[i] = _mm256_xor_si256(_mm256_shuffle_epi8(ctr, bswap), rk2[0]);
			ctr = _mm256_add_epi64(ctr, step);
		}
		for (int r = 1; r < 10; r++) {
			for (int i = 0; i < AES_VECS; i++) {
				x[i] = _mm256_aesenc_epi128(x[i], rk2[r]);
			}
		}
		for (int i = 0; i < AES_VECS; i++) {
			x[i] = _mm256_aesenclast_epi128(x[i], rk2[10]);
		}

		if (outlen >= 16 * AES_BLOCKS) {
			for (int i = 0; i < AES_VECS; i++) {
				_mm256_storeu_si256((__m256i *)(out + 32 * i), x[i]);
			}
			out += 16 * AES_BLOCKS;
			outlen -= 16 * AES_BLOCKS;
		} else {
			for (int i = 0; i < AES_VECS; i++) {
				_mm256_store_si256((__m256i *)(tail + 32 * i), x[i]);
			}
			memcpy(out, tail, outlen);
			outlen = 0;
		}
	}
}

#elif defined(AESCTR)

int AES128_CTR(unsigned char *output, size_t outputByteLen, const unsigned char *input, size_t inputByteLen);

void snova_pk_expand(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen) {
	AES128_CTR(out, outlen, in, inlen);
}

#else

#define RATE_LANES (SHAKE128_RATE / 8)

#if __AVX512F__

#define PARALLELISM 8
#undef ROL
#include "keccak_avx512.h"
typedef KeccakP1600times8_SIMD512_states pkx_states_t;
typedef __m512i pkx_lane_t;
#define PKX_PERMUTE KeccakP1600times8_PermuteAll_24rounds
#define PKX_SET1(x) _mm512_set1_epi64((long long)(x))
#define PKX_COUNTER(b) \
	_mm512_set_epi64((long long)(b) + 7, (long long)(b) + 6, (long long)(b) + 5, (long long)(b) + 4, (long long)(b) + 3, \
	                 (long long)(b) + 2, (long long)(b) + 1, (long long)(b))
#define PKX_XOR(a, b) _mm512_xor_si512(a, b)

// The XKCP extractor uses scatter stores, which are slow. A plain transpose is faster.
static inline void pkx_extract(uint8_t *out, const pkx_states_t *states) {
	const uint64_t *lanes = (const uint64_t *)states->A;
	for (size_t idx = 0; idx < PARALLELISM; idx++) {
		for (size_t lane = 0; lane < RATE_LANES; lane++) {
			memcpy(out + (idx * RATE_LANES + lane) * 8, &lanes[lane * PARALLELISM + idx], 8);
		}
	}
}

#else

#define PARALLELISM 4
#include "keccak_avx2.h"
typedef KeccakP1600times4_states pkx_states_t;
typedef __m256i pkx_lane_t;
#define PKX_PERMUTE KeccakP1600times4_PermuteAll_24rounds
#define PKX_SET1(x) _mm256_set1_epi64x((long long)(x))
#define PKX_COUNTER(b) _mm256_set_epi64x((long long)(b) + 3, (long long)(b) + 2, (long long)(b) + 1, (long long)(b))
#define PKX_XOR(a, b) _mm256_xor_si256(a, b)

/**
 * Transpose the first 21 lanes of the 4 interleaved states to 4 consecutive blocks of 168 bytes.
 * Uses 4x4 transposes of 64-bit lanes for lanes 0-19, and scalar stores for lane 20.
 */
static inline void pkx_extract(uint8_t *out, const pkx_states_t *states) {
	const __m256i *lanes = (const __m256i *)states->A;
	uint8_t *out0 = out;
	uint8_t *out1 = out + 1 * SHAKE128_RATE;
	uint8_t *out2 = out + 2 * SHAKE128_RATE;
	uint8_t *out3 = out + 3 * SHAKE128_RATE;

	for (size_t lane = 0; lane < 20; lane += 4) {
		__m256i l0 = _mm256_load_si256(&lanes[lane + 0]);
		__m256i l1 = _mm256_load_si256(&lanes[lane + 1]);
		__m256i l2 = _mm256_load_si256(&lanes[lane + 2]);
		__m256i l3 = _mm256_load_si256(&lanes[lane + 3]);

		__m256i lo01 = _mm256_unpacklo_epi64(l0, l1);
		__m256i hi01 = _mm256_unpackhi_epi64(l0, l1);
		__m256i lo23 = _mm256_unpacklo_epi64(l2, l3);
		__m256i hi23 = _mm256_unpackhi_epi64(l2, l3);

		_mm256_storeu_si256((__m256i *)(out0 + lane * 8), _mm256_permute2x128_si256(lo01, lo23, 0x20));
		_mm256_storeu_si256((__m256i *)(out1 + lane * 8), _mm256_permute2x128_si256(hi01, hi23, 0x20));
		_mm256_storeu_si256((__m256i *)(out2 + lane * 8), _mm256_permute2x128_si256(lo01, lo23, 0x31));
		_mm256_storeu_si256((__m256i *)(out3 + lane * 8), _mm256_permute2x128_si256(hi01, hi23, 0x31));
	}

	const uint64_t *lane20 = (const uint64_t *)&lanes[20];
	memcpy(out0 + 160, &lane20[0], 8);
	memcpy(out1 + 160, &lane20[1], 8);
	memcpy(out2 + 160, &lane20[2], 8);
	memcpy(out3 + 160, &lane20[3], 8);
}

#endif

#define PKX_BLOCK_BYTES (PARALLELISM * SHAKE128_RATE)

_Static_assert(SEED_LENGTH_PUBLIC % 8 == 0, "The counter must be lane aligned");
_Static_assert(SEED_LENGTH_PUBLIC + 16 <= SHAKE128_RATE, "Seed too long");

/**
 * SNOVA-SHAKE: SHAKE128(seed || counter) for counter = 0, 1, 2,...; each instance yielding one 168 byte block.
 * The 64-bit little-endian counter is in lane inlen / 8, the SHAKE padding in the next lane and in lane 20.
 */
void snova_pk_expand(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen) {
	uint64_t seed_lanes[RATE_LANES] = {0};
	pkx_lane_t template_lanes[RATE_LANES];
	alignas(64) pkx_states_t states;
	alignas(64) uint8_t tail[PKX_BLOCK_BYTES];

	const size_t counter_lane = SEED_LENGTH_PUBLIC / 8;
	(void)inlen;

	memcpy(seed_lanes, in, SEED_LENGTH_PUBLIC);
	seed_lanes[counter_lane + 1] ^= 0x1F;
	seed_lanes[RATE_LANES - 1] ^= 0x8000000000000000ULL;

	for (size_t lane = 0; lane < RATE_LANES; lane++) {
		template_lanes[lane] = PKX_SET1(seed_lanes[lane]);
	}

	uint64_t block = 0;
	while (outlen > 0) {
		for (size_t lane = 0; lane < RATE_LANES; lane++) {
			states.A[lane] = template_lanes[lane];
		}
		for (size_t lane = RATE_LANES; lane < 25; lane++) {
			states.A[lane] = PKX_SET1(0);
		}
		states.A[counter_lane] = PKX_XOR(states.A[counter_lane], PKX_COUNTER(block));
		block += PARALLELISM;

		PKX_PERMUTE(&states);

		if (outlen >= PKX_BLOCK_BYTES) {
			pkx_extract(out, &states);
			out += PKX_BLOCK_BYTES;
			outlen -= PKX_BLOCK_BYTES;
		} else {
			pkx_extract(tail, &states);
			memcpy(out, tail, outlen);
			outlen = 0;
		}
	}
}

#endif
