// SPDX-License-Identifier: MIT

/**
 * Optimized q=16 implementation for AVX2 and GFNI. Requires r <= 8.
 *
 * This implementation is based on code written by the authors, which was then optimized with the assistance of Claude Code.
 *
 * Copyright (c) 2026 SNOVA TEAM
 */

#include <immintrin.h>
#include <stdalign.h>
#include <stdint.h>
#include <string.h>

#include "snova.h"
#include "symmetric.h"

#if 0
static inline uint16_t gf16_expand(const uint8_t a) {
	uint16_t val = a | (a << 3) | (a << 6) | (a << 9);
	return val & 0x1111;
}

static inline uint16_t gf16_compress(const uint16_t a) {
	uint16_t val = (a & 0xf) ^ ((a & 0xf0) >> 3) ^ ((a & 0xf00) >> 6) ^ ((a & 0xf000) >> 9);
	return (val ^ ((val & 0xf0) >> 3) ^ (val >> 4)) & 0xf;
}

static inline uint8_t gfni_cleanup(const uint8_t val) {
	return (val ^ ((val & 0xf0) >> 3) ^ (val >> 4)) & 0xf;
}

/**
 * Constant time function. CT is according to valgrind
 */
static inline uint32_t ct_is_not_zero(uint8_t val) {
	// return (val | (val >> 1) | (val >> 2) | (val >> 3)) & 1;
	return val != 0;
}
#else

#define gf16_expand(a) (((a) | ((a) << 3) | ((a) << 6) | ((a) << 9)) & 0x1111)
#define gf16_compress(a) (((a) & 0xf) ^ (((a) >> 3) & 0xe) ^ (((a) >> 6) & 0xe) ^ (((a) >> 7) & 0x1) ^ (((a) >> 9) & 0xe) ^ (((a) >> 10) & 0x3) ^ (((a) >> 12) & 0xe) ^ (((a) >> 13) & 0x7))
#define gfni_cleanup(val) (((val) ^ (((val) & 0xf0) >> 3) ^ ((val) >> 4)) & 0xf)

#define ct_is_not_zero(val) ((val) != 0)

#endif

/**
 * Utilities
 */

static inline void convert_bytes_to_GF(uint8_t *gf_array, const uint8_t *byte_array, size_t num) {
	for (size_t idx = 0; idx < num / 2; idx++) {
		gf_array[2 * idx] = byte_array[idx] & 0xf;
		gf_array[2 * idx + 1] = byte_array[idx] >> 4;
	}
	if (num & 1) {
		gf_array[num - 1] = byte_array[num / 2] & 0xf;
	}
}

// Used to compress PK (genkey) and SIG(sign)
static inline void compress_gf(uint8_t *byte_array, const uint8_t *gf_array, size_t num) {
	for (size_t idx = 0; idx < num / 2; idx++) {
		byte_array[idx] = gf_array[2 * idx] ^ (gf_array[2 * idx + 1] << 4);
	}
	if (num & 1) {
		byte_array[num / 2] = gf_array[num - 1];
	}
}

static inline void hash_combined(uint8_t *hash_out, const uint8_t *digest, const size_t len_digest, const uint8_t *pk_seed,
                                 const uint8_t *salt) {
	if (len_digest == BYTES_DIGEST) {
		// The usual digest length. The one-shot SHAKE256 is faster
		uint8_t data[BYTES_PK_HASH + BYTES_DIGEST + BYTES_SALT];
		memcpy(data, pk_seed, BYTES_PK_HASH);
		memcpy(data + BYTES_PK_HASH, digest, BYTES_DIGEST);
		memcpy(data + BYTES_PK_HASH + BYTES_DIGEST, salt, BYTES_SALT);
		shake256(hash_out, BYTES_HASH, data, sizeof(data));
	} else {
		shake_t state;
		shake256_init(&state);
		shake_absorb(&state, pk_seed, BYTES_PK_HASH);
		shake_absorb(&state, digest, len_digest);
		shake_absorb(&state, salt, BYTES_SALT);
		shake_finalize(&state);
		shake_squeeze(hash_out, BYTES_HASH, &state);
	}
}

/**
 * GFNI implementation
 *
 * All bulk arithmetic is done on matrices in "row pair" format: rows 2 * p and 2 * p + 1 of a GF(16) matrix share a
 * byte vector, with the even row in the low nibbles and the odd row in the high nibbles. Multiplication of a row pair by
 * a 2 x 2 block (a b ; c d) over GF(16) is a linear map on bytes,
 *
 *     (x0, x1) -> (a * x0 + b * x1, c * x0 + d * x1)
 *
 * and therefore a single gf2p8affineqb. Each instruction performs 128 multiplications in GF(16), and the result needs no
 * further reduction. The 8 x 8 bit matrix of a block, a "quad", is itself linear in (a, b, c, d) and is also calculated
 * using gf2p8affineqb. There are no memory accesses that depend on secret data.
 *
 * In this format SNOVA can be evaluated using ordinary matrix products. With V = v * l, O = o * l, N = n * l and LR = l * r:
 *
 * - The whipped signature W is an (N x LR) matrix. Element [ni * l + i1][ab * r + j1] is (S^ab * sig[ni])[i1][j1].
 * - The whipped central map is W^t * P[mi] * W for all mi. As W^t is used as the multiplier for P, the m1 matrices P[mi]
 *   are concatenated and handled simultaneously.
 * - The sums over alpha are matrix products too. The factors that only depend on A, B, q1 and q2 are in gfni_abq_t.
 */

_Static_assert(SNOVA_r <= 8, "Not supported by the GFNI implementation");

#define ROUND_UP(x, n) (((x) + (n) - 1) / (n) * (n))

#define VL (SNOVA_v * SNOVA_l)
#define OL (SNOVA_o * SNOVA_l)
#define NL (SNOVA_n * SNOVA_l)
#define OLR (SNOVA_o * SNOVA_lr)

// Number of row pairs
#define VL_P ((VL + 1) / 2)
#define OL_P ((OL + 1) / 2)
#define NL_P ((NL + 1) / 2)
#define LR_P ((SNOVA_lr + 1) / 2)

// Row strides in bytes. The rows of concatenated matrices have room to read or write a full vector at any column.
#define OL_S ROUND_UP(OL, 32)
#define LR_S ROUND_UP(SNOVA_lr, 32)
#define MVL_S ROUND_UP(SNOVA_m1 *VL + 32, 32)
#define MOL_S ROUND_UP(SNOVA_m1 *OL + 32, 32)
#define MNL_S ROUND_UP(SNOVA_m1 *NL + 32, 32)

// Row strides in quads
#define VL_Q ROUND_UP(VL_P, 16)
#define OL_Q ROUND_UP(OL_P, 16)
#define NL_Q ROUND_UP(NL_P, 16)
#define LR_Q ROUND_UP(LR_P, 16)

/**
 * The alphas are grouped by mi_prime. For every (mi_prime, mi) there are LANES values of alpha, padded with zeros to an
 * even number. A lane is the combination of mi and one of these alphas.
 */
#define LANES ROUND_UP((SNOVA_alpha + SNOVA_m1 - 1) / SNOVA_m1, 2)
#define OLANES (SNOVA_o * LANES)
#define OLANES_S ROUND_UP(OLANES, 32)

// Row strides for vectors [l][lane] and [r][lane], in bytes
#define LLN_S ROUND_UP((SNOVA_l - 1) * OLANES + OLANES_S, 32)
#define RLN_S ROUND_UP((SNOVA_r - 1) * OLANES + OLANES_S, 32)

/**
 * Tables that depend on A, B, q1 and q2 only. These are public.
 */
typedef struct {
	// q2 (x) B, [mi_prime][row pair (b1, k1)][j1][lane]
	uint8_t q2B[SNOVA_m1][LR_P * LLN_S];
	// q1, [mi_prime][a1][lane]
	uint8_t q1[SNOVA_m1][SNOVA_l][OLANES_S];
	// A, [mi_prime][i1][k1][lane]
	uint8_t A[SNOVA_m1][SNOVA_r2][OLANES_S];
} gfni_abq_t;

/**
 * For the sum over alpha of the Kronecker products with A and B, the lanes are rows. A row pair of lanes is identified by
 * k = mi_prime * LANES / 2 + slot / 2.
 */
#define R2_P ((SNOVA_r2 + 1) / 2)
#define KQ ROUND_UP(SNOVA_m1 * LANES / 2, 16)

typedef struct {
	// q1 (x) A^t, [mi_prime][row pair (b1, k1)][i1][lane]
	uint8_t q1A[SNOVA_m1][LR_P * RLN_S];
	// Q1 and Q2^t, [mi_prime][i1][k1][j1][lane], repeated for all j1 < l or j1 < r
	uint8_t Q1[SNOVA_m1][SNOVA_l2 * LLN_S];
	uint8_t Q2[SNOVA_m1][SNOVA_l2 * RLN_S];
	// Quads of A and B, [mi][row pair (ti1, tj2) or (ti2, tj2)][k]. Here A[ti1][tj2] and B[tj2][ti2].
	uint64_t AQ[SNOVA_o][R2_P][KQ];
	uint64_t BQ[SNOVA_o][LR_P][KQ];
} gfni_abq_sign_t;

#if SNOVA_l == 5
/**
 * Tables to convert cells to row pairs, see pack_cells. Indices are odd row of cells, start position is odd, and cell.
 */
typedef struct {
	uint8_t even[32];   // Byte that contains the even row
	uint8_t odd[32];    // Byte that contains the odd row
	uint8_t select[32]; // Nibble to use from even
	uint8_t swap[32];   // 0xff if the nibbles are reversed
} pack_tab_t;
#endif

/**
 * Precomputed tables, generated by gen_abq.c:
 *
 * - fixed_abq_tab and fixed_abq_sign_tab, see above
 * - The powers of S: S_cell[ab][i1], S_whip[i1][k1][ab][j1], and S_repeat, the shuffle that repeats a row of the signature
 *   for all powers of S
 * - pack_tab if l is 5
 */
#ifdef SNOVA_GEN_TABLES
static alignas(64) gfni_abq_t fixed_abq_tab;
static alignas(64) gfni_abq_sign_t fixed_abq_sign_tab;
static alignas(32) uint8_t S_cell[SNOVA_l][32];
static alignas(32) uint8_t S_whip[SNOVA_l2][LR_S];
static alignas(32) uint8_t S_repeat[LR_S];
#if SNOVA_l == 5
static alignas(32) pack_tab_t pack_tab[2][2][3];
#endif
#else
#include "abq_gfni.h"
#endif

/**
 * Utilities for GFNI
 */

#define GFNI_INLINE static SNOVA_FORCE_INLINE

#define LOAD256(p) _mm256_loadu_si256((const __m256i *)(p))
#define STORE256(p, x) _mm256_storeu_si256((__m256i *)(p), x)
#define AFFINE256(x, m) _mm256_gf2p8affine_epi64_epi8(x, m, 0)

// Reduce the (accumulated) products of gf2p8mulb to GF(16) using gf2p8affineqb. The result is in the low or high nibble.
#define REDUCE_LO _mm256_set1_epi64x((long long)0x91b264c800000000ull)
#define REDUCE_HI _mm256_set1_epi64x((long long)0x0000000091b264c8ull)

// Even and odd rows of a row pair
#define ROW_EVEN(x) _mm256_and_si256(x, _mm256_set1_epi8(0xf))
#define ROW_ODD(x) _mm256_and_si256(_mm256_srli_epi16(x, 4), _mm256_set1_epi8(0xf))

GFNI_INLINE uint64_t load64(const uint8_t *p) {
	uint64_t x;
	memcpy(&x, p, 8);
	return x;
}

GFNI_INLINE void store64(uint8_t *p, uint64_t x) {
	memcpy(p, &x, 8);
}

// Sum of all bytes. The result is in the first byte, other bytes are undefined.
GFNI_INLINE __m128i sum_bytes(__m256i x) {
	__m128i y = _mm_xor_si128(_mm256_castsi256_si128(x), _mm256_extracti128_si256(x, 1));
	y = _mm_xor_si128(y, _mm_srli_si128(y, 8));
	y = _mm_xor_si128(y, _mm_srli_epi64(y, 32));
	y = _mm_xor_si128(y, _mm_srli_epi32(y, 16));
	return _mm_xor_si128(y, _mm_srli_epi16(y, 8));
}

/**
 * Quads
 */

// Maps a to the coefficients of x in bit 0..3 of a * x, for both nibbles.
#define QUAD_BIT0 0x0108040210804020ll
#define QUAD_BIT1 0x02090c062090c060ll
#define QUAD_BIT2 0x0402090c402090c0ll
#define QUAD_BIT3 0x0804020980402090ll

// 16 quads from 16 pairs of bytes (a | b << 4, c | d << 4)
GFNI_INLINE void quads16(uint64_t *quad, __m256i abcd) {
	const __m256i swap = _mm256_broadcastsi128_si256(_mm_setr_epi8(1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14));

	__m256i x = _mm256_permutevar8x32_epi32(abcd, _mm256_setr_epi32(0, 2, 4, 6, 1, 3, 5, 7));
	x = _mm256_shuffle_epi8(x, swap);

	__m256i bit0 = AFFINE256(x, _mm256_set1_epi64x(QUAD_BIT0));
	__m256i bit1 = AFFINE256(x, _mm256_set1_epi64x(QUAD_BIT1));
	__m256i bit2 = AFFINE256(x, _mm256_set1_epi64x(QUAD_BIT2));
	__m256i bit3 = AFFINE256(x, _mm256_set1_epi64x(QUAD_BIT3));

	__m256i lo32 = _mm256_unpacklo_epi8(bit3, bit2);
	__m256i lo10 = _mm256_unpacklo_epi8(bit1, bit0);
	__m256i hi32 = _mm256_unpackhi_epi8(bit3, bit2);
	__m256i hi10 = _mm256_unpackhi_epi8(bit1, bit0);

	STORE256(quad, _mm256_unpacklo_epi16(lo32, lo10));
	STORE256(quad + 4, _mm256_unpackhi_epi16(lo32, lo10));
	STORE256(quad + 8, _mm256_unpacklo_epi16(hi32, hi10));
	STORE256(quad + 12, _mm256_unpackhi_epi16(hi32, hi10));
}

// A single quad, in all 64 bit elements. The first two bytes are (c | d << 4, a | b << 4).
GFNI_INLINE __m256i quad1(__m128i cdab) {
	__m128i bit0 = _mm_gf2p8affine_epi64_epi8(cdab, _mm_set1_epi64x(QUAD_BIT0), 0);
	__m128i bit1 = _mm_gf2p8affine_epi64_epi8(cdab, _mm_set1_epi64x(QUAD_BIT1), 0);
	__m128i bit2 = _mm_gf2p8affine_epi64_epi8(cdab, _mm_set1_epi64x(QUAD_BIT2), 0);
	__m128i bit3 = _mm_gf2p8affine_epi64_epi8(cdab, _mm_set1_epi64x(QUAD_BIT3), 0);
	return _mm256_broadcastq_epi64(_mm_unpacklo_epi16(_mm_unpacklo_epi8(bit3, bit2), _mm_unpacklo_epi8(bit1, bit0)));
}

// Transpose 2 x 2 blocks of nibbles
GFNI_INLINE __m256i transpose_nibbles(__m256i x) {
	__m256i t = _mm256_and_si256(_mm256_xor_si256(x, _mm256_srli_epi16(x, 4)), _mm256_set1_epi16(0x00f0));
	return _mm256_xor_si256(x, _mm256_xor_si256(t, _mm256_slli_epi16(t, 4)));
}

/**
 * Transpose a matrix of row pairs, using blocks of 16 x 32 elements. Here rows_p is the number of row pairs of src and cols_p
 * the number of row pairs of dst. As only full blocks are written, dst must have a multiple of 16 row pairs.
 */
GFNI_INLINE void transpose_pairs(uint8_t *dst, size_t dst_s, const uint8_t *src, size_t src_s, int rows_p, int cols_p) {
	for (int i1 = 0; i1 < rows_p; i1 += 8)
		for (int j1 = 0; j1 < cols_p; j1 += 16) {
			__m256i x[8], y[8];
			for (int k1 = 0; k1 < 8; k1++) {
				x[k1] = _mm256_setzero_si256();
				if (i1 + k1 < rows_p) {
					x[k1] = transpose_nibbles(LOAD256(src + (i1 + k1) * src_s + 2 * j1));
				}
			}
			// Three perfect shuffles transpose a 8 x 8 matrix
			for (int k1 = 0; k1 < 4; k1++) {
				y[2 * k1] = _mm256_unpacklo_epi16(x[k1], x[k1 + 4]);
				y[2 * k1 + 1] = _mm256_unpackhi_epi16(x[k1], x[k1 + 4]);
			}
			for (int k1 = 0; k1 < 4; k1++) {
				x[2 * k1] = _mm256_unpacklo_epi16(y[k1], y[k1 + 4]);
				x[2 * k1 + 1] = _mm256_unpackhi_epi16(y[k1], y[k1 + 4]);
			}
			for (int k1 = 0; k1 < 4; k1++) {
				y[2 * k1] = _mm256_unpacklo_epi16(x[k1], x[k1 + 4]);
				y[2 * k1 + 1] = _mm256_unpackhi_epi16(x[k1], x[k1 + 4]);
			}
			for (int k1 = 0; k1 < 8; k1++) {
				_mm_storeu_si128((__m128i *)(dst + (j1 + k1) * dst_s + 2 * i1), _mm256_castsi256_si128(y[k1]));
				_mm_storeu_si128((__m128i *)(dst + (j1 + k1 + 8) * dst_s + 2 * i1), _mm256_extracti128_si256(y[k1], 1));
			}
		}
}

// The quads of a row pair of matrix A, quad[k] is for columns 2 * k and 2 * k + 1.
GFNI_INLINE void quads_row(uint64_t *quad, const uint8_t *a, int num_cols) {
	for (int i1 = 0; i1 < num_cols; i1 += 32) {
		quads16(&quad[i1 / 2], transpose_nibbles(LOAD256(a + i1)));
	}
}

// The quads of a column pair of A^t, given the row pair of A. Here quad[p] is for rows 2 * p and 2 * p + 1 of A^t.
GFNI_INLINE void quads_col(uint64_t *quad, const uint8_t *a, int num_cols) {
	for (int i1 = 0; i1 < num_cols; i1 += 32) {
		quads16(&quad[i1 / 2], LOAD256(a + i1));
	}
}

/**
 * Accumulate the product of quad and x. If fence is set, the asm prevents the compiler from changing the order of the additions.
 * Otherwise a fully unrolled loop over k may result in many accumulators being spilled to the stack. For long loops the fence
 * makes the code slightly slower.
 */
GFNI_INLINE __m256i mac(__m256i acc, __m256i x, __m256i quad, int fence) {
	__m256i sum = _mm256_xor_si256(acc, AFFINE256(x, quad));
#if defined(__GNUC__)
	if (fence) {
		__asm__("" : "+x"(sum));
	}
#else
	(void)fence;
#endif
	return sum;
}

/**
 * Multiply and accumulate for up to 6 row pairs and up to 2 vectors per row pair
 */
GFNI_INLINE void matmul_kernel(uint8_t *res, size_t res_s, const uint64_t *quad, size_t quad_k, size_t quad_p,
                               const uint8_t *vec, size_t vec_s, int num_k, int num_k2, size_t vec_s2, int num_p, int num_vec,
                               int add) {
	__m256i a0, a1, a2, a3, a4, a5, b0, b1, b2, b3, b4, b5;
	a0 = a1 = a2 = a3 = a4 = a5 = b0 = b1 = b2 = b3 = b4 = b5 = _mm256_setzero_si256();

#define KERNEL_LOAD(n)                            \
    if (num_p > n)                                \
    {                                             \
        a##n = LOAD256(res + n * res_s);          \
        if (num_vec > 1)                          \
        {                                         \
            b##n = LOAD256(res + n * res_s + 32); \
        }                                         \
    }
#define KERNEL_MAC(n)                                                 \
    if (num_p > n)                                                    \
    {                                                                 \
        __m256i qv = _mm256_set1_epi64x((long long)quad[n * quad_p]); \
        a##n = mac(a##n, v0, qv, num_k2 > 1);                         \
        if (num_vec > 1)                                              \
        {                                                             \
            b##n = mac(b##n, v1, qv, num_k2 > 1);                     \
        }                                                             \
    }
#define KERNEL_STORE(n)                           \
    if (num_p > n)                                \
    {                                             \
        STORE256(res + n * res_s, a##n);          \
        if (num_vec > 1)                          \
        {                                         \
            STORE256(res + n * res_s + 32, b##n); \
        }                                         \
    }

	if (add) {
		KERNEL_LOAD(0)
		KERNEL_LOAD(1)
		KERNEL_LOAD(2)
		KERNEL_LOAD(3)
		KERNEL_LOAD(4)
		KERNEL_LOAD(5)
	}

	for (int k2 = 0; k2 < num_k2; k2++) {
		const uint8_t *v = vec + k2 * vec_s2;
SNOVA_UNROLL(5)
		for (int k1 = 0; k1 < num_k; k1++) {
			__m256i v0 = LOAD256(v);
			__m256i v1 = num_vec > 1 ? LOAD256(v + 32) : v0;
			KERNEL_MAC(0)
			KERNEL_MAC(1)
			KERNEL_MAC(2)
			KERNEL_MAC(3)
			KERNEL_MAC(4)
			KERNEL_MAC(5)
			quad += quad_k;
			v += vec_s;
		}
	}

	KERNEL_STORE(0)
	KERNEL_STORE(1)
	KERNEL_STORE(2)
	KERNEL_STORE(3)
	KERNEL_STORE(4)
	KERNEL_STORE(5)
}

GFNI_INLINE void matmul_rows(uint8_t *res, size_t res_s, const uint64_t *quad, size_t quad_k, size_t quad_p,
                             const uint8_t *vec, size_t vec_s, int num_k, int num_k2, size_t vec_s2, int num_p, int num_vec,
                             int add) {
	int p1 = 0;
	for (; p1 + 6 <= num_p; p1 += 6) {
		matmul_kernel(res + p1 * res_s, res_s, quad + p1 * quad_p, quad_k, quad_p, vec, vec_s, num_k, num_k2, vec_s2, 6,
		              num_vec, add);
	}
	if (num_p % 6) {
		matmul_kernel(res + p1 * res_s, res_s, quad + p1 * quad_p, quad_k, quad_p, vec, vec_s, num_k, num_k2, vec_s2,
		              num_p % 6, num_vec, add);
	}
}

/**
 * Matrix multiplication of row pairs with two levels of k,
 *
 *     res[p] (+)= sum_k2 sum_k1 quad[k2 * num_k + k1][p] * vec[k2][k1]
 *
 * for k1 < num_k, k2 < num_k2 and p < num_p. Vectors have num_cols columns, rounded up to a multiple of 32. Here res_s,
 * vec_s (for k1) and vec_s2 (for k2) are strides in bytes, quad_k and quad_p are the strides for k and p in quads. All sizes
 * must be compile time constants.
 */
GFNI_INLINE void matmul2(uint8_t *res, size_t res_s, const uint64_t *quad, size_t quad_k, size_t quad_p, const uint8_t *vec,
                         size_t vec_s, int num_k, int num_k2, size_t vec_s2, int num_p, int num_cols, int add) {
	int c1 = 0;
	for (; c1 + 32 < num_cols; c1 += 64) {
		matmul_rows(res + c1, res_s, quad, quad_k, quad_p, vec + c1, vec_s, num_k, num_k2, vec_s2, num_p, 2, add);
	}
	if (((num_cols + 31) / 32) & 1) {
		matmul_rows(res + c1, res_s, quad, quad_k, quad_p, vec + c1, vec_s, num_k, num_k2, vec_s2, num_p, 1, add);
	}
}

/**
 * Matrix multiplication of row pairs
 *
 *     res[p] (+)= sum_k quad[k][p] * vec[k]
 *
 * for k < num_k and p < num_p. Vectors have num_cols columns, rounded up to a multiple of 32. Here res_s and vec_s are strides
 * in bytes, quad_k and quad_p are the strides for k and p in quads. All sizes must be compile time constants.
 */
GFNI_INLINE void matmul(uint8_t *res, size_t res_s, const uint64_t *quad, size_t quad_k, size_t quad_p, const uint8_t *vec,
                        size_t vec_s, int num_k, int num_p, int num_cols, int add) {
	matmul2(res, res_s, quad, quad_k, quad_p, vec, vec_s, num_k, 1, 0, num_p, num_cols, add);
}

/**
 * Clear the stack that was used by a function that handles secrets. Clearing the variables is not sufficient, as the compiler
 * also stores copies of secrets in the stack frame, e.g. when it runs out of registers. This also clears the padding of P22,
 * which contains T12^t * P12 without F21 * T12.
 *
 * The function must not be inlined and must be called from a small wrapper, such that the function that is defined here uses
 * the same part of the stack. Here size is the total size of all arrays of the function and of the functions it calls, and
 * STACK_MARGIN is for everything else. The vector registers are cleared first, as these may be saved to the stack too.
 *
 * CLEAR_REGS clears the general purpose and mask registers that are not preserved by a function call when the function returns.
 * Requires GCC 11 or clang 15. As neither this nor vzeroall clears zmm16 - zmm31, CLEAR_ZMM_HIGH is used for AVX512.
 * Other compilers do not clear zmm16 - zmm31.
 */
#if defined(__has_attribute)
#if __has_attribute(zero_call_used_regs)
#define CLEAR_REGS __attribute__((zero_call_used_regs("all")))
#endif
#endif
#ifndef CLEAR_REGS
#define CLEAR_REGS
#endif

#if defined(__AVX512F__) && defined(__GNUC__)
#define CLEAR_ZMM(n) __asm__ __volatile__("vpxord %%zmm" #n ", %%zmm" #n ", %%zmm" #n ::: "xmm" #n);
#define CLEAR_ZMM_HIGH                                      \
    CLEAR_ZMM(16) CLEAR_ZMM(17) CLEAR_ZMM(18) CLEAR_ZMM(19) \
    CLEAR_ZMM(20) CLEAR_ZMM(21) CLEAR_ZMM(22) CLEAR_ZMM(23) \
    CLEAR_ZMM(24) CLEAR_ZMM(25) CLEAR_ZMM(26) CLEAR_ZMM(27) \
    CLEAR_ZMM(28) CLEAR_ZMM(29) CLEAR_ZMM(30) CLEAR_ZMM(31)
#else
#define CLEAR_ZMM_HIGH
#endif

#define STACK_MARGIN 8192
DEFINE_CLEAR_REGS(clear_regs)
#define GFNI_NOINLINE static SNOVA_ATTR_NOINLINE
#define DEFINE_CLEAR_STACK(name, size)                                        \
    GFNI_NOINLINE CLEAR_REGS NO_STACK_PROTECTOR void name(void)               \
    {                                                                         \
        alignas(32) uint8_t stack[CLEAR_STACK_SIZE((size) + STACK_MARGIN)];   \
        clear_regs();                                                         \
        _mm256_zeroall();                                                     \
        CLEAR_ZMM_HIGH                                                        \
        snova_secure_clear(stack, sizeof(stack));                             \
    }

// Keep the buffer x of the caller allocated until here. This prevents a tail call to the function that clears the stack: that
// call would reuse the frame of the caller and clear the part of the stack that holds x instead of the part below it.
#if defined(__GNUC__)
#define KEEP_FRAME(x) __asm__ __volatile__("" : : "r"(x) : "memory")
#else
// The volatile store after the call also prevents the tail call
#define KEEP_FRAME(x)                             \
    do {                                          \
        void *volatile keep_frame_ = (void *)(x); \
        (void)keep_frame_;                        \
    } while (0)
#endif

/**
 * Expanded keys. These are stored in expanded_SK and expanded_PK, which do not guarantee any alignment.
 */
#define BYTES_PK_ID BYTES_PK_HASH

typedef struct {
	uint8_t P11[VL_P * MVL_S]; // [row pair][mi][col]
	uint8_t F12[VL_Q * MOL_S]; // [row pair][mi][col]
	uint8_t F21[VL_Q * MOL_S]; // Transposed, [col pair][mi][row]
	uint8_t T12[VL_P * OL_S];  // [row pair][col]
	uint8_t sk_seed[SEED_LENGTH_PRIVATE];
	uint8_t pk_id[BYTES_PK_ID]; // pk_hash or pk_seed
} gfni_SK;

typedef struct {
	uint8_t P[NL_P * MNL_S];    // [row pair][mi][col]
	uint8_t pk_id[BYTES_PK_ID]; // pk_hash or pk_seed
} gfni_PK;

_Static_assert(sizeof(gfni_SK) <= sizeof(expanded_SK), "gfni_SK size error");
_Static_assert(sizeof(gfni_PK) <= sizeof(expanded_PK), "gfni_PK size error");

/**
 * Conversion of the public XOF output to row pairs.
 *
 * The pack functions may write past the end of a row. As mi is increasing this is either overwritten or in the padding.
 */

// Offset of P11, P12 and P21, in cells
#define P11_CELL(mi) ((mi) * SNOVA_v * SNOVA_v)
#define P12_CELL(mi) (SNOVA_m1 * SNOVA_v * SNOVA_v + (mi) * SNOVA_v * SNOVA_o)
#define P21_CELL(mi) (SNOVA_m1 * SNOVA_v * SNOVA_n + (mi) * SNOVA_v * SNOVA_o)

// Vectors may be read past the end
#define PUB_PAD 96
#define PUB_BYTES (NUM_GEN_PUB_BYTES + PUB_PAD)

#if SNOVA_l == 4

// Cells are 8 bytes, [i1][j1 / 2]. These are converted to row pairs directly, without unpacking.
#define CELL_BYTES 8

// Convert one row of cells to 2 row pairs
GFNI_INLINE void pack_cell_row(uint8_t *dst, size_t dst_s, const uint8_t *src, int num_cells) {
	const __m256i even = _mm256_broadcastsi128_si256(_mm_setr_epi8(0, 0, 1, 1, 4, 4, 5, 5, 8, 8, 9, 9, 12, 12, 13, 13));
	const __m256i odd = _mm256_broadcastsi128_si256(_mm_setr_epi8(2, 2, 3, 3, 6, 6, 7, 7, 10, 10, 11, 11, 14, 14, 15, 15));
	const __m256i split = _mm256_setr_epi32(0, 2, 4, 6, 1, 3, 5, 7);

	for (int nj = 0; nj < num_cells; nj += 4) {
		__m256i cells = LOAD256(src + nj * CELL_BYTES);
		__m256i x = _mm256_shuffle_epi8(cells, even);
		__m256i y = _mm256_shuffle_epi8(cells, odd);

		__m256i res = _mm256_and_si256(x, _mm256_set1_epi16(0x000f));
		res = _mm256_or_si256(res, _mm256_slli_epi16(_mm256_and_si256(y, _mm256_set1_epi16(0x000f)), 4));
		res = _mm256_or_si256(res, _mm256_and_si256(_mm256_srli_epi16(x, 4), _mm256_set1_epi16(0x0f00)));
		res = _mm256_or_si256(res, _mm256_and_si256(y, _mm256_set1_epi16((short)0xf000)));
		res = _mm256_permutevar8x32_epi32(res, split);

		_mm_storeu_si128((__m128i *)(dst + nj * 4), _mm256_castsi256_si128(res));
		_mm_storeu_si128((__m128i *)(dst + dst_s + nj * 4), _mm256_extracti128_si256(res, 1));
	}
}

// Row pairs of a (rows x cols) matrix of cells
GFNI_INLINE void pack_rows(uint8_t *dst, size_t dst_s, const uint8_t *pub, size_t cell, int rows, int cols) {
	for (int ni = 0; ni < rows; ni++) {
		pack_cell_row(dst + 2 * ni * dst_s, dst_s, pub + (cell + ni * cols) * CELL_BYTES, cols);
	}
}

// Inverse of pack_rows for P22
static void compress_P22(uint8_t *pk, const uint8_t *P22) {
	alignas(32) uint8_t P22t[ROUND_UP(OL_P, 16) * MOL_S];

	// The transpose has two consecutive columns in one byte.
	for (int mi = 0; mi < SNOVA_m1; mi++) {
		transpose_pairs(P22t + mi * OL, MOL_S, P22 + mi * OL, MOL_S, OL_P, OL_P);
	}

	for (int mi = 0; mi < SNOVA_m1; mi++)
		for (int ni = 0; ni < SNOVA_o; ni++)
			for (int nj = 0; nj < SNOVA_o; nj++) {
				int x, y;
				memcpy(&x, P22t + 2 * nj * MOL_S + mi * OL + ni * 4, 4);
				memcpy(&y, P22t + (2 * nj + 1) * MOL_S + mi * OL + ni * 4, 4);
				_mm_storel_epi64((__m128i *)(pk + ((mi * SNOVA_o + ni) * SNOVA_o + nj) * CELL_BYTES),
				                 _mm_unpacklo_epi8(_mm_cvtsi32_si128(x), _mm_cvtsi32_si128(y)));
			}
}

// Row pairs of P
static void pack_P(uint8_t *P, const uint8_t *pub, const uint8_t *P22) {
	for (int mi = 0; mi < SNOVA_m1; mi++) {
		for (int ni = 0; ni < SNOVA_v; ni++) {
			uint8_t *dst = P + 2 * ni * MNL_S + mi * NL;
			pack_cell_row(dst, MNL_S, pub + (P11_CELL(mi) + ni * SNOVA_v) * CELL_BYTES, SNOVA_v);
			pack_cell_row(dst + VL, MNL_S, pub + (P12_CELL(mi) + ni * SNOVA_o) * CELL_BYTES, SNOVA_o);
		}
		for (int ni = 0; ni < SNOVA_o; ni++) {
			uint8_t *dst = P + 2 * (SNOVA_v + ni) * MNL_S + mi * NL;
			pack_cell_row(dst, MNL_S, pub + (P21_CELL(mi) + ni * SNOVA_v) * CELL_BYTES, SNOVA_v);
			pack_cell_row(dst + VL, MNL_S, P22 + (mi * SNOVA_o + ni) * SNOVA_o * CELL_BYTES, SNOVA_o);
		}
	}
}

#elif SNOVA_l == 5

/**
 * Cells are 25 nibbles and may start halfway a byte. As l is odd, every two rows of cells give 5 row pairs. Each row of cells
 * contributes to 3 row pairs,
 *
 *     even row of cells: (0, 1), (2, 3), (4, -)
 *     odd row of cells:  (-, 0), (1, 2), (3, 4)
 *
 * All 15 bytes of a cell are obtained from a single load. Three consecutive cells use a different order for the row pairs,
 * such that these can be combined using masks. The result is rotated for the second and third row pair. In the upper lanes are
 * the next three cells.
 */
GFNI_INLINE __m256i pack_cells(const uint8_t *src, size_t cell, const pack_tab_t *tab) {
	const uint8_t *src0 = src + cell * SNOVA_l2 / 2;
	const uint8_t *src1 = src + (cell + 3) * SNOVA_l2 / 2;
	__m256i cells = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_loadu_si128((const __m128i *)src0)),
	                                        _mm_loadu_si128((const __m128i *)src1), 1);

	// Get the bytes that contain the even and the odd row. The required nibbles are always different.
	__m256i x = _mm256_shuffle_epi8(cells, LOAD256(tab->even));
	__m256i y = _mm256_shuffle_epi8(cells, LOAD256(tab->odd));
	x = _mm256_xor_si256(y, _mm256_and_si256(_mm256_xor_si256(x, y), LOAD256(tab->select)));

	// Swap nibbles if the even row is in the high nibble. The swap is a bit permutation.
	const __m256i swapped = AFFINE256(x, _mm256_set1_epi64x(0x1020408001020408ll));
	return _mm256_xor_si256(x, _mm256_and_si256(_mm256_xor_si256(x, swapped), LOAD256(tab->swap)));
}

// Select 5 bytes of each
GFNI_INLINE __m256i combine_cells(__m256i x, __m256i y, __m256i z) {
	const __m256i mask_x = _mm256_broadcastsi128_si256(_mm_setr_epi8(-1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0));
	const __m256i mask_y = _mm256_broadcastsi128_si256(_mm_setr_epi8(0, 0, 0, 0, 0, -1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0));
	const __m256i mask_z = _mm256_broadcastsi128_si256(_mm_setr_epi8(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, -1, -1, -1, 0));
	return _mm256_or_si256(_mm256_and_si256(x, mask_x),
	                       _mm256_or_si256(_mm256_and_si256(y, mask_y), _mm256_and_si256(z, mask_z)));
}

// Get the 3 row pairs of 6 cells.
GFNI_INLINE void pack_cells6(__m256i *res, const uint8_t *src, size_t cell, int odd) {
	const __m256i rotate1 = _mm256_broadcastsi128_si256(_mm_setr_epi8(5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 0, 1, 2, 3, 4, -1));
	const __m256i rotate2 = _mm256_broadcastsi128_si256(_mm_setr_epi8(10, 11, 12, 13, 14, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, -1));
	const pack_tab_t *tab = pack_tab[odd][cell & 1];

	__m256i x = pack_cells(src, cell, &tab[0]);
	__m256i y = pack_cells(src, cell + 1, &tab[1]);
	__m256i z = pack_cells(src, cell + 2, &tab[2]);
	res[0] = combine_cells(x, y, z);
	res[1] = _mm256_shuffle_epi8(combine_cells(z, x, y), rotate1);
	res[2] = _mm256_shuffle_epi8(combine_cells(y, z, x), rotate2);
}

/**
 * Convert two rows of cells to 5 row pairs, or a single row to 3 row pairs if src1 is NULL. Up to 26 bytes past the end of the
 * row are written.
 */
GFNI_INLINE void pack_cell_rows(uint8_t *dst, size_t dst_s, const uint8_t *src0, size_t cell0, const uint8_t *src1,
                                size_t cell1, int num_cells) {
	for (int nj = 0; nj < num_cells; nj += 6) {
		const int num_p = src1 ? 5 : 3;
		__m256i res[5];

		pack_cells6(res, src0, cell0 + nj, 0);
		if (src1) {
			__m256i last = res[2];
			pack_cells6(&res[2], src1, cell1 + nj, 1);
			res[2] = _mm256_or_si256(res[2], last);
		}
		for (int p1 = 0; p1 < num_p; p1++) {
			_mm_storeu_si128((__m128i *)(dst + p1 * dst_s + nj * SNOVA_l), _mm256_castsi256_si128(res[p1]));
			_mm_storeu_si128((__m128i *)(dst + p1 * dst_s + (nj + 3) * SNOVA_l), _mm256_extracti128_si256(res[p1], 1));
		}
	}
}

// Row pairs of a (rows x cols) matrix of cells
GFNI_INLINE void pack_rows(uint8_t *dst, size_t dst_s, const uint8_t *pub, size_t cell, int rows, int cols) {
	for (int ni = 0; ni < rows; ni += 2) {
		pack_cell_rows(dst + (ni / 2) * SNOVA_l * dst_s, dst_s, pub, cell + ni * cols, ni + 1 < rows ? pub : NULL,
		               cell + (ni + 1) * cols, cols);
	}
}

// Inverse of pack_rows for P22
static void compress_P22(uint8_t *pk, const uint8_t *P22) {
	uint8_t P22_gf[SNOVA_m1 * SNOVA_o * SNOVA_o * SNOVA_l2];

	for (int mi = 0; mi < SNOVA_m1; mi++)
		for (int ni = 0; ni < SNOVA_o; ni++)
			for (int nj = 0; nj < SNOVA_o; nj++)
				for (int i1 = 0; i1 < SNOVA_l; i1++)
					for (int j1 = 0; j1 < SNOVA_l; j1++) {
						const int row = ni * SNOVA_l + i1;
						P22_gf[((mi * SNOVA_o + ni) * SNOVA_o + nj) * SNOVA_l2 + i1 * SNOVA_l + j1] =
						    (P22[(row / 2) * MOL_S + mi * OL + nj * SNOVA_l + j1] >> (4 * (row & 1))) & 0xf;
					}
	compress_gf(pk, P22_gf, NUMGF_PK);
}

// Row pairs of P. A row pair may contain rows of different cells.
static void pack_P(uint8_t *P, const uint8_t *pub, const uint8_t *P22) {
	for (int mi = 0; mi < SNOVA_m1; mi++)
		for (int ni = 0; ni < SNOVA_n; ni += 2) {
			uint8_t *dst = P + (ni / 2) * SNOVA_l * MNL_S + mi * NL;
			const uint8_t *src[2] = {NULL, NULL};
			size_t cell_v[2] = {0};
			size_t cell_o[2] = {0};

			for (int i1 = 0; i1 < 2 && ni + i1 < SNOVA_n; i1++) {
				const int nk = ni + i1 - SNOVA_v;
				if (nk < 0) {
					src[i1] = pub;
					cell_v[i1] = P11_CELL(mi) + (ni + i1) * SNOVA_v;
					cell_o[i1] = P12_CELL(mi) + (ni + i1) * SNOVA_o;
				} else {
					src[i1] = P22;
					cell_v[i1] = P21_CELL(mi) + nk * SNOVA_v;
					cell_o[i1] = (mi * SNOVA_o + nk) * SNOVA_o;
				}
			}
			pack_cell_rows(dst, MNL_S, pub, cell_v[0], src[1] ? pub : NULL, cell_v[1], SNOVA_v);
			pack_cell_rows(dst + VL, MNL_S, src[0], cell_o[0], src[1], cell_o[1], SNOVA_o);
		}
}

#else

// A row of cells is first unpacked to one element per byte. Up to 96 bytes past the end are used.
#define CELL_ROW_S (SNOVA_n * SNOVA_l2 + 128)

// Uses dst[-1] as a cell may start halfway a byte.
GFNI_INLINE void unpack_cells(uint8_t *dst, const uint8_t *src, size_t cell, int num_cells) {
	const size_t start = cell * SNOVA_l2;
	const uint8_t previous = dst[-1];

	src += start / 2;
	dst -= start & 1;
	for (int i1 = 0; i1 < num_cells * SNOVA_l2 + 1; i1 += 32) {
		__m256i x = _mm256_cvtepu8_epi16(_mm_loadu_si128((const __m128i *)(src + i1 / 2)));
		STORE256(dst + i1, _mm256_and_si256(_mm256_or_si256(x, _mm256_slli_epi16(x, 4)), _mm256_set1_epi8(0xf)));
	}
	dst += start & 1;
	dst[-1] = previous;
	memset(dst + num_cells * SNOVA_l2, 0, 96);
}

// Combine every element with the element that is l positions further.
GFNI_INLINE void combine_rows(uint8_t *dst, const uint8_t *src, int num_cells) {
	for (int i1 = 0; i1 < num_cells * SNOVA_l2; i1 += 32) {
		STORE256(dst + i1, _mm256_or_si256(LOAD256(src + i1), _mm256_slli_epi16(LOAD256(src + i1 + SNOVA_l), 4)));
	}
	memset(dst + num_cells * SNOVA_l2, 0, 96);
}

/**
 * Concatenate pieces of l bytes. Unless l == 5 only a single piece is used.
 */
#if SNOVA_l == 5
#define NUM_PIECES 3
GFNI_INLINE __m128i concat_pieces(const uint8_t *x, const uint8_t *y, const uint8_t *z) {
	const __m128i mask_x = _mm_setr_epi8(-1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
	const __m128i mask_y = _mm_setr_epi8(0, 0, 0, 0, 0, -1, -1, -1, -1, -1, 0, 0, 0, 0, 0, 0);
	const __m128i mask_z = _mm_setr_epi8(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, -1, -1, -1, 0);
	__m128i res = _mm_and_si128(_mm_loadu_si128((const __m128i *)x), mask_x);
	res = _mm_or_si128(res, _mm_and_si128(_mm_loadu_si128((const __m128i *)(y - 5)), mask_y));
	return _mm_or_si128(res, _mm_and_si128(_mm_loadu_si128((const __m128i *)(z - 10)), mask_z));
}
#else
#define NUM_PIECES 1
GFNI_INLINE __m128i concat_pieces(const uint8_t *x, const uint8_t *y, const uint8_t *z) {
	(void)y;
	(void)z;
	return _mm_cvtsi64_si128((long long)(load64(x) & ((1ull << (8 * SNOVA_l)) - 1)));
}
#endif

// Convert two (unpacked) rows of cells to num_pairs row pairs.
GFNI_INLINE void pack_cell_rows(uint8_t *dst, size_t dst_s, const uint8_t *cells0, const uint8_t *cells1, int num_pairs,
                                int num_cells) {
	uint8_t pairs0[CELL_ROW_S];
	uint8_t pairs1[CELL_ROW_S];
	combine_rows(pairs0, cells0, num_cells);
	combine_rows(pairs1, cells1, num_cells);

	for (int nj = 0; nj < num_cells; nj += NUM_PIECES)
		for (int p1 = 0; p1 < num_pairs; p1++) {
			const int offset = nj * SNOVA_l2;
			const uint8_t *x;
			__m128i res;

			if (2 * p1 == SNOVA_l - 1) {
				// Last row of cells0 and first row of cells1
				x = cells1 + offset;
				res = _mm_slli_epi16(concat_pieces(x, x + SNOVA_l2, x + 2 * SNOVA_l2), 4);
				x = cells0 + offset + 2 * p1 * SNOVA_l;
				res = _mm_or_si128(res, concat_pieces(x, x + SNOVA_l2, x + 2 * SNOVA_l2));
			} else {
				x = offset + (2 * p1 < SNOVA_l ? pairs0 + 2 * p1 * SNOVA_l : pairs1 + (2 * p1 - SNOVA_l) * SNOVA_l);
				res = concat_pieces(x, x + SNOVA_l2, x + 2 * SNOVA_l2);
			}
			_mm_storeu_si128((__m128i *)(dst + p1 * dst_s + nj * SNOVA_l), res);
		}
}

// Row pairs of a (rows x cols) matrix of cells
GFNI_INLINE void pack_rows(uint8_t *dst, size_t dst_s, const uint8_t *pub, size_t cell, int rows, int cols) {
	uint8_t cells[2][32 + CELL_ROW_S] = {0};

	for (int ni = 0; ni < rows; ni += 2) {
		// The number of rows may be odd
		const int num_ni = ni + 1 < rows ? 2 : 1;
		if (num_ni == 1) {
			memset(cells[1], 0, sizeof(cells[1]));
		}
		for (int i1 = 0; i1 < num_ni; i1++) {
			unpack_cells(cells[i1] + 32, pub, cell + (ni + i1) * cols, cols);
		}
		pack_cell_rows(dst + (ni / 2) * SNOVA_l * dst_s, dst_s, cells[0] + 32, cells[1] + 32, (num_ni * SNOVA_l + 1) / 2, cols);
	}
}

// Inverse of pack_rows for P22
static void compress_P22(uint8_t *pk, const uint8_t *P22) {
	uint8_t P22_gf[SNOVA_m1 * SNOVA_o * SNOVA_o * SNOVA_l2];

	for (int mi = 0; mi < SNOVA_m1; mi++)
		for (int ni = 0; ni < SNOVA_o; ni++)
			for (int nj = 0; nj < SNOVA_o; nj++)
				for (int i1 = 0; i1 < SNOVA_l; i1++)
					for (int j1 = 0; j1 < SNOVA_l; j1++) {
						const int row = ni * SNOVA_l + i1;
						P22_gf[((mi * SNOVA_o + ni) * SNOVA_o + nj) * SNOVA_l2 + i1 * SNOVA_l + j1] =
						    (P22[(row / 2) * MOL_S + mi * OL + nj * SNOVA_l + j1] >> (4 * (row & 1))) & 0xf;
					}
	compress_gf(pk, P22_gf, NUMGF_PK);
}

// Row pairs of P. A row pair may contain rows of different cells.
static void pack_P(uint8_t *P, const uint8_t *pub, const uint8_t *P22) {
	uint8_t cells[2][32 + CELL_ROW_S] = {0};

	for (int mi = 0; mi < SNOVA_m1; mi++)
		for (int ni = 0; ni < SNOVA_n; ni += 2) {
			const int num_ni = ni + 1 < SNOVA_n ? 2 : 1;
			if (num_ni == 1) {
				memset(cells[1], 0, sizeof(cells[1]));
			}
			for (int i1 = 0; i1 < num_ni; i1++) {
				const int nk = ni + i1 - SNOVA_v;
				uint8_t *row = cells[i1] + 32;
				if (nk < 0) {
					unpack_cells(row, pub, P11_CELL(mi) + (ni + i1) * SNOVA_v, SNOVA_v);
					unpack_cells(row + SNOVA_v * SNOVA_l2, pub, P12_CELL(mi) + (ni + i1) * SNOVA_o, SNOVA_o);
				} else {
					unpack_cells(row, pub, P21_CELL(mi) + nk * SNOVA_v, SNOVA_v);
					unpack_cells(row + SNOVA_v * SNOVA_l2, P22, (mi * SNOVA_o + nk) * SNOVA_o, SNOVA_o);
				}
			}
			pack_cell_rows(P + (ni / 2) * SNOVA_l * MNL_S + mi * NL, MNL_S, cells[0] + 32, cells[1] + 32,
			               (num_ni * SNOVA_l + 1) / 2, SNOVA_n);
		}
}

#endif

/**
 * Expand T12 to row pairs. Shared by genkey and sk_expand
 */
#define T12_S ROUND_UP(OL + 8, 32)
static void expand_T12_gfni(uint8_t *T12, const uint8_t *seed) {
	uint8_t sk_data[(SNOVA_o * SNOVA_v * SNOVA_l + 1) / 2];
	uint8_t T12coef[SNOVA_o * SNOVA_v * SNOVA_l];
	alignas(32) uint8_t T12_gf[2 * VL_P * T12_S] = {0};
	alignas(32) uint8_t cell[32];

	shake256(sk_data, sizeof(sk_data), seed, SEED_LENGTH_PRIVATE);
	convert_bytes_to_GF(T12coef, sk_data, SNOVA_o * SNOVA_v * SNOVA_l);

	for (int ni = 0; ni < SNOVA_v; ni++)
		for (int nj = 0; nj < SNOVA_o; nj++) {
			uint8_t *q = &T12coef[(ni * SNOVA_o + nj) * SNOVA_l];
			__m256i sum = _mm256_setzero_si256();
			for (int k1 = 0; k1 < SNOVA_l; k1++) {
				sum = _mm256_xor_si256(sum, _mm256_gf2p8mul_epi8(_mm256_set1_epi8((char)q[k1]), LOAD256(S_cell[k1])));
			}
			STORE256(cell, AFFINE256(sum, REDUCE_LO));

			for (int i1 = 0; i1 < SNOVA_l; i1++) {
				store64(&T12_gf[(ni * SNOVA_l + i1) * T12_S + nj * SNOVA_l],
				        load64(cell + i1 * SNOVA_l) & ((1ull << (8 * SNOVA_l)) - 1));
			}
		}

	for (int i1 = 0; i1 < VL_P; i1++)
		for (int j1 = 0; j1 < OL_S; j1 += 32) {
			__m256i even = LOAD256(&T12_gf[2 * i1 * T12_S + j1]);
			__m256i odd = LOAD256(&T12_gf[(2 * i1 + 1) * T12_S + j1]);
			STORE256(&T12[i1 * OL_S + j1], _mm256_or_si256(even, _mm256_slli_epi16(odd, 4)));
		}
}

/**
 * Large buffers that only contain public data. These are allocated by the caller of the function that handles secrets, such
 * that they are outside the part of the stack that is cleared.
 */
typedef struct {
	alignas(32) uint8_t pub[PUB_BYTES];
	alignas(32) uint8_t P11[VL_Q * MVL_S]; // P11 or its transpose
	alignas(32) uint8_t P12[VL_P * MOL_S];
} public_buf_t;

/**
 * Optimized version of genkey.
 *
 * Calculates F21 = T12^t * P11 + P21 and P22 = F21 * T12 + T12^t * P12.
 */
GFNI_NOINLINE int gfni_genkeys(uint8_t *pk, uint8_t *sk, const uint8_t *seed, public_buf_t *pb) {
	alignas(32) uint8_t T12[VL_P * OL_S];
	alignas(32) uint64_t T12_quad[VL_P * OL_Q];

	expand_T12_gfni(T12, seed + SEED_LENGTH_PUBLIC);
	for (int i1 = 0; i1 < VL_P; i1++) {
		quads_col(&T12_quad[i1 * OL_Q], &T12[i1 * OL_S], OL);
	}

	/**
	 * Gen Public matrix but not ABQ
	 */
	uint8_t *pub = pb->pub;
	uint8_t *P11 = pb->P11;
	uint8_t *P12 = pb->P12;
	alignas(32) uint8_t F21[OL_P * MVL_S];

	snova_pk_expand(pub, NUM_GEN_PUB_BYTES, seed, SEED_LENGTH_PUBLIC);
	for (int mi = 0; mi < SNOVA_m1; mi++) {
		pack_rows(P11 + mi * VL, MVL_S, pub, P11_CELL(mi), SNOVA_v, SNOVA_v);
		pack_rows(P12 + mi * OL, MOL_S, pub, P12_CELL(mi), SNOVA_v, SNOVA_o);
		pack_rows(F21 + mi * VL, MVL_S, pub, P21_CELL(mi), SNOVA_o, SNOVA_v);
	}

	/**
	 * Calculate F21 and P22
	 */
	alignas(32) uint8_t P22[OL_P * MOL_S];
	alignas(32) uint64_t F21_quad[OL_P * VL_Q];

	matmul(F21, MVL_S, T12_quad, OL_Q, 1, P11, MVL_S, VL_P, OL_P, SNOVA_m1 * VL, 1);
	matmul(P22, MOL_S, T12_quad, OL_Q, 1, P12, MOL_S, VL_P, OL_P, SNOVA_m1 * OL, 0);

	for (int mi = 0; mi < SNOVA_m1; mi++) {
		for (int i1 = 0; i1 < OL_P; i1++) {
			quads_row(&F21_quad[i1 * VL_Q], &F21[i1 * MVL_S + mi * VL], VL);
		}
		// The columns of T12 past OL are zero, so the columns that follow those of mi do not change.
		matmul(P22 + mi * OL, MOL_S, F21_quad, 1, VL_Q, T12, OL_S, VL_P, OL_P, OL, 1);
	}

	/**
	 * Output public and secret keys
	 */
	memcpy(pk, seed, SEED_LENGTH_PUBLIC);
	compress_P22(pk + SEED_LENGTH_PUBLIC, P22);
	memcpy(sk, seed, SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE);

	shake256(sk + SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE, BYTES_PK_HASH, pk, BYTES_PK);

	return 0;
}

#define STACK_EXPAND_T12 (2 * SNOVA_o * SNOVA_v * SNOVA_l + 2 * VL_P * T12_S)
#define STACK_PACK (8 * (SNOVA_n * SNOVA_l2 + 160))
#define STACK_GENKEYS                                                                                          \
    (STACK_EXPAND_T12 + STACK_PACK + VL_P * OL_S + 8 * VL_P * OL_Q + OL_P * MVL_S + OL_P * MOL_S + 8 * OL_P * VL_Q + \
     ROUND_UP(OL_P, 16) * MOL_S + NUMGF_PK)

DEFINE_CLEAR_STACK(clear_stack_genkeys, STACK_GENKEYS)

int SNOVA_NAMESPACE(genkeys)(uint8_t *pk, uint8_t *sk, const uint8_t *seed) {
	public_buf_t pb;
	int res = gfni_genkeys(pk, sk, seed, &pb);
	clear_stack_genkeys();
	KEEP_FRAME(&pb);
	return res;
}

/**
 * SK expansion. Calculates F12 = P11 * T12 + P12 and the transpose of F21 = T12^t * P11 + P21.
 */
GFNI_NOINLINE int gfni_sk_expand(expanded_SK *skx_out, const uint8_t *sk, public_buf_t *pb) {
	gfni_SK *skx = (gfni_SK *)skx_out;

	memcpy(skx->sk_seed, sk + SEED_LENGTH_PUBLIC, SEED_LENGTH_PRIVATE);
	memcpy(skx->pk_id, sk + SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE, BYTES_PK_HASH);

	alignas(32) uint64_t T12_quad[VL_P * OL_Q];

	expand_T12_gfni(skx->T12, skx->sk_seed);
	for (int i1 = 0; i1 < VL_P; i1++) {
		quads_col(&T12_quad[i1 * OL_Q], &skx->T12[i1 * OL_S], OL);
	}

	uint8_t *pub = pb->pub;
	uint8_t *P11t = pb->P11;
	uint8_t *P12 = pb->P12;
	alignas(32) uint8_t F21[OL_P * MVL_S];
	alignas(32) uint8_t F12t[OL_P * MVL_S];

	snova_pk_expand(pub, NUM_GEN_PUB_BYTES, sk, SEED_LENGTH_PUBLIC);
	for (int mi = 0; mi < SNOVA_m1; mi++) {
		pack_rows(skx->P11 + mi * VL, MVL_S, pub, P11_CELL(mi), SNOVA_v, SNOVA_v);
		pack_rows(P12 + mi * OL, MOL_S, pub, P12_CELL(mi), SNOVA_v, SNOVA_o);
		pack_rows(F21 + mi * VL, MVL_S, pub, P21_CELL(mi), SNOVA_o, SNOVA_v);
	}
	for (int mi = 0; mi < SNOVA_m1; mi++) {
		transpose_pairs(P11t + mi * VL, MVL_S, skx->P11 + mi * VL, MVL_S, VL_P, VL_P);
	}

	/**
	 * Calculate F12, F21
	 */
	matmul(F21, MVL_S, T12_quad, OL_Q, 1, skx->P11, MVL_S, VL_P, OL_P, SNOVA_m1 * VL, 1);
	matmul(F12t, MVL_S, T12_quad, OL_Q, 1, P11t, MVL_S, VL_P, OL_P, SNOVA_m1 * VL, 0);

	for (int mi = 0; mi < SNOVA_m1; mi++) {
		transpose_pairs(skx->F21 + mi * OL, MOL_S, F21 + mi * VL, MVL_S, OL_P, VL_P);
		transpose_pairs(skx->F12 + mi * OL, MOL_S, F12t + mi * VL, MVL_S, OL_P, VL_P);
	}
	for (int i1 = 0; i1 < VL_P * MOL_S; i1++) {
		skx->F12[i1] ^= P12[i1];
	}

	return 0;
}

#define STACK_SK_EXPAND \
    (STACK_EXPAND_T12 + STACK_PACK + 8 * VL_P * OL_Q + 2 * OL_P * MVL_S)

DEFINE_CLEAR_STACK(clear_stack_sk_expand, STACK_SK_EXPAND)

int SNOVA_NAMESPACE(sk_expand)(expanded_SK *skx_out, const uint8_t *sk) {
	public_buf_t pb;
	int res = gfni_sk_expand(skx_out, sk, &pb);
	clear_stack_sk_expand();
	KEEP_FRAME(&pb);
	return res;
}

/**
 * Whip the (vinegar part of the) signature
 */
GFNI_INLINE void whip_signature(uint8_t *whipped_sig, uint64_t *whipped_quad, const uint8_t *signature_in_GF, int num_cells) {
	for (int ni = 0; ni < num_cells; ni++)
		for (int b1 = 0; b1 < LR_S; b1 += 32) {
			__m256i row[SNOVA_l];
			for (int k1 = 0; k1 < SNOVA_l; k1++) {
				__m128i x = _mm_loadu_si128((const __m128i *)(signature_in_GF + (ni * SNOVA_l + k1) * SNOVA_r));
				row[k1] = _mm256_shuffle_epi8(_mm256_broadcastsi128_si256(x), LOAD256(&S_repeat[b1]));
			}

			for (int i1 = 0; i1 < SNOVA_l; i1++) {
				__m256i sum = _mm256_setzero_si256();
				for (int k1 = 0; k1 < SNOVA_l; k1++) {
					sum = _mm256_xor_si256(sum, _mm256_gf2p8mul_epi8(row[k1], LOAD256(&S_whip[i1 * SNOVA_l + k1][b1])));
				}

				const int idx = ni * SNOVA_l + i1;
				uint8_t *dst = whipped_sig + (idx / 2) * LR_S + b1;
				if (idx & 1) {
					STORE256(dst, _mm256_xor_si256(LOAD256(dst), AFFINE256(sum, REDUCE_HI)));
				} else {
					STORE256(dst, AFFINE256(sum, REDUCE_LO));
				}
			}
		}

	// Quads of the transpose
	for (int i1 = 0; i1 < (num_cells * SNOVA_l + 1) / 2; i1++) {
		quads_col(&whipped_quad[i1 * LR_Q], &whipped_sig[i1 * LR_S], SNOVA_lr);
	}
}

/**
 * Evaluate the whipped central map, sum_t1 = W^t * P * W.
 *
 * Used by sign for P11 and by verify for P. P is (num_rows x num_rows) with row stride P_s.
 */
GFNI_INLINE void eval_central_map(uint8_t *sum_t1, uint8_t *sum_t0, uint64_t *quad, const uint8_t *P, size_t P_s,
                                  const uint8_t *whipped_sig, const uint64_t *whipped_quad, int num_rows) {
	const int num_p = (num_rows + 1) / 2;
	const int quad_s = ROUND_UP(num_p, 16);

	// Left, transposed whipped_sig. All mi simultaneously
	matmul(sum_t0, P_s, whipped_quad, LR_Q, 1, P, P_s, num_p, LR_P, SNOVA_m1 * num_rows, 0);

	// Right
	for (int mi = 0; mi < SNOVA_m1; mi++) {
		for (int i1 = 0; i1 < LR_P; i1++) {
			quads_row(&quad[i1 * quad_s], &sum_t0[i1 * P_s + mi * num_rows], num_rows);
		}
		matmul(sum_t1 + mi * LR_P * LR_S, LR_S, quad, 1, quad_s, whipped_sig, LR_S, num_p, LR_P, SNOVA_lr, 0);
	}
}

/**
 * The central map for sign. The large stages of sign are separate functions, such that these use the same part of the stack.
 */
#define STACK_CENTRAL (LR_P * MVL_S + 8 * LR_P * VL_Q)

GFNI_NOINLINE void eval_central_map_sign(uint8_t *sum_t1, const uint8_t *P11, const uint8_t *whipped_sig,
                                         const uint64_t *whipped_quad) {
	alignas(32) uint8_t sum_t0[LR_P * MVL_S];
	alignas(32) uint64_t quad[LR_P * VL_Q];

	eval_central_map(sum_t1, sum_t0, quad, P11, MVL_S, whipped_sig, whipped_quad, VL);
}

/**
 * Apply A, B, q1 and q2, aka E matrix
 */
GFNI_NOINLINE void apply_ABQ(uint8_t *res, const uint8_t *sum_t1, const gfni_abq_t *abq) {
	alignas(32) uint64_t quad[LR_P * LR_Q];
	alignas(32) uint8_t sum_B[LR_P * LLN_S];
	alignas(32) uint8_t res_lanes[SNOVA_r][SNOVA_l][OLANES_S] = {0};

	for (int mi = 0; mi < SNOVA_m1; mi++) {
		// Right, apply q2 and B
		for (int i1 = 0; i1 < LR_P; i1++) {
			quads_row(&quad[i1 * LR_Q], &sum_t1[(mi * LR_P + i1) * LR_S], SNOVA_lr);
		}
		matmul(sum_B, LLN_S, quad, 1, LR_Q, abq->q2B[mi], LLN_S, LR_P, LR_P, SNOVA_l * OLANES, 0);

		// Left, apply q1 and A. These are different for every lane. Padding is removed as A and q1 are zero.
		for (int j1 = 0; j1 < SNOVA_l; j1++)
			for (int b1 = 0; b1 < OLANES_S; b1 += 32) {
				__m256i sum_q1[SNOVA_r];
				for (int k1 = 0; k1 < SNOVA_r; k1++) {
					__m256i sum = _mm256_setzero_si256();
					for (int a1 = 0; a1 < SNOVA_l; a1++) {
						const int idx = a1 * SNOVA_r + k1;
						__m256i x = LOAD256(&sum_B[(idx / 2) * LLN_S + j1 * OLANES + b1]);
						x = (idx & 1) ? ROW_ODD(x) : ROW_EVEN(x);
						sum = _mm256_xor_si256(sum, _mm256_gf2p8mul_epi8(x, LOAD256(&abq->q1[mi][a1][b1])));
					}
					sum_q1[k1] = AFFINE256(sum, REDUCE_LO);
				}
				for (int i1 = 0; i1 < SNOVA_r; i1++) {
					__m256i sum = LOAD256(&res_lanes[i1][j1][b1]);
					for (int k1 = 0; k1 < SNOVA_r; k1++) {
						__m256i a = LOAD256(&abq->A[mi][i1 * SNOVA_r + k1][b1]);
						sum = _mm256_xor_si256(sum, _mm256_gf2p8mul_epi8(sum_q1[k1], a));
					}
					STORE256(&res_lanes[i1][j1][b1], sum);
				}
			}
	}

	// Sum over alpha
	for (int mi = 0; mi < SNOVA_o; mi++)
		for (int i1 = 0; i1 < SNOVA_r; i1++)
			for (int j1 = 0; j1 < SNOVA_l; j1++) {
				uint8_t val = 0;
				for (int k1 = 0; k1 < LANES; k1++) {
					val ^= res_lanes[i1][j1][mi * LANES + k1];
				}
				res[mi * SNOVA_lr + i1 * SNOVA_l + j1] = gfni_cleanup(val);
			}
}

/**
 * Multiply cells by Q1 or Q2, which are different for every lane. The columns are [j1][lane] for j1 < num_cols, which are handled
 * as a single row such that all bytes of the vectors are used. The rows of Q have the same layout.
 */
GFNI_INLINE void apply_Q(uint8_t *res, const uint8_t *cells, size_t stride, const uint8_t *Q, int num_cols) {
	for (int ni = 0; ni < SNOVA_o; ni++)
		for (int b1 = 0; b1 < num_cols * OLANES; b1 += 32) {
			__m256i row[SNOVA_l];
			for (int k1 = 0; k1 < SNOVA_l; k1++) {
				const int idx = ni * SNOVA_l + k1;
				__m256i x = LOAD256(&cells[(idx / 2) * stride + b1]);
				row[k1] = (idx & 1) ? ROW_ODD(x) : ROW_EVEN(x);
			}
			for (int i1 = 0; i1 < SNOVA_l; i1++) {
				__m256i sum = _mm256_setzero_si256();
				for (int k1 = 0; k1 < SNOVA_l; k1++) {
					__m256i q = LOAD256(&Q[(i1 * SNOVA_l + k1) * stride + b1]);
					sum = _mm256_xor_si256(sum, _mm256_gf2p8mul_epi8(row[k1], q));
				}

				const int idx = ni * SNOVA_l + i1;
				uint8_t *dst = &res[(idx / 2) * stride + b1];
				if (idx & 1) {
					STORE256(dst, _mm256_xor_si256(LOAD256(dst), AFFINE256(sum, REDUCE_HI)));
				} else {
					STORE256(dst, AFFINE256(sum, REDUCE_LO));
				}
			}
		}
}

/**
 * The Gauss matrix is stored as row pairs. Its size is rounded up to an even number. The last column is the right hand side,
 * the column before that is not used. Columns are aligned to the right, such that the number of vectors to process decreases
 * as soon as possible. A column pair is always in a single vector.
 */
#define GAUSS_N ROUND_UP(OLR, 2)
#define GAUSS_P (GAUSS_N / 2)
#define GAUSS_S ROUND_UP(GAUSS_N + 2, 32)
#define GAUSS_PAD (GAUSS_S - GAUSS_N - 2)
#define GAUSS_B ((GAUSS_P + 15) / 16)

/**
 * Layout of the products with A and B.
 *
 * The results of apply_Q, one lane per byte, are transposed such that every row pair is a pair of lanes. These are
 * [mi_prime][row pair (mi, slot)][ti][idx][tj1], with ti = ti2 for F21 and ti = ti1 for F12. The sum over alpha of the
 * Kronecker products with A and B are then matrix products with the quads of A and B, which are public and precomputed.
 */
#define LP_ROWS ROUND_UP(OLANES / 2, 16)
#define TR_BYTES (16 * ((OL_P + 7) / 8))
#define Y1_S ROUND_UP((SNOVA_l - 1) * OL + TR_BYTES, 32)
#define Y2_S ROUND_UP((SNOVA_r - 1) * OL + TR_BYTES, 32)
#define Y_S (Y1_S > Y2_S ? Y1_S : Y2_S)
#define G1_S ROUND_UP(SNOVA_l * OL, 32)
#define G2_S ROUND_UP(SNOVA_r * OL, 32)

#if SNOVA_r % 2
// Elements of a row of the Gauss matrix, 32 columns starting at [tj2][0][0]
GFNI_INLINE __m256i gauss_elements(const uint8_t *G1, const uint8_t *G2, int row, int tj2) {
	const int mi = row / SNOVA_lr;
	const int ti1 = row % SNOVA_lr / SNOVA_l;
	const int ti2 = row % SNOVA_l;
	const int idx1 = ti1 * SNOVA_r + tj2;
	const int idx2 = ti2 * SNOVA_r + tj2;

	__m256i x = LOAD256(&G1[(mi * R2_P + idx1 / 2) * G1_S + ti2 * OL]);
	__m256i y = LOAD256(&G2[(mi * LR_P + idx2 / 2) * G2_S + ti1 * OL]);
	x = (idx1 & 1) ? _mm256_srli_epi16(x, 4) : x;
	y = (idx2 & 1) ? _mm256_srli_epi16(y, 4) : y;
	return ROW_EVEN(_mm256_xor_si256(x, y));
}
#endif

/**
 * Compute the coefficients of Xo and Xo^t and put into gauss matrix. The columns have order [tj2][idx][tj1].
 */
GFNI_NOINLINE void gen_gauss_matrix(uint8_t *gauss, const gfni_SK *skx, const uint64_t *whipped_quad, const gfni_abq_t *abq,
                                    const gfni_abq_sign_t *abqs) {
	// Whipped F21 and F12, transposed
	alignas(32) uint8_t whipped_F21[LR_P * MOL_S];
	alignas(32) uint8_t whipped_F12[LR_P * MOL_S];

	matmul(whipped_F21, MOL_S, whipped_quad, LR_Q, 1, skx->F21, MOL_S, VL_P, LR_P, SNOVA_m1 * OL, 0);
	matmul(whipped_F12, MOL_S, whipped_quad, LR_Q, 1, skx->F12, MOL_S, VL_P, LR_P, SNOVA_m1 * OL, 0);

	alignas(32) uint64_t quad[LR_P * OL_Q];
	alignas(32) uint8_t temp1[OL_P * RLN_S];
	alignas(32) uint8_t temp2[OL_P * RLN_S];
	alignas(32) uint8_t lanes[SNOVA_m1 * LP_ROWS * Y_S];
	// [mi][row pair (ti1, tj2)][ti2][idx][tj1] and [mi][row pair (ti2, tj2)][ti1][idx][tj1]
	alignas(32) uint8_t G1[SNOVA_o * R2_P * G1_S + 32];
	alignas(32) uint8_t G2[SNOVA_o * LR_P * G2_S + 32];

	// The transpose does not write all columns that are used by matmul
	memset(lanes, 0, sizeof(lanes));

	// Apply q2, B and Q1 to whipped F21
	for (int mi = 0; mi < SNOVA_m1; mi++) {
		for (int i1 = 0; i1 < LR_P; i1++) {
			quads_col(&quad[i1 * OL_Q], &whipped_F21[i1 * MOL_S + mi * OL], OL);
		}
		matmul(temp1, LLN_S, quad, OL_Q, 1, abq->q2B[mi], LLN_S, LR_P, OL_P, SNOVA_l * OLANES, 0);
		apply_Q(temp2, temp1, LLN_S, abqs->Q1[mi], SNOVA_l);
		for (int ti2 = 0; ti2 < SNOVA_l; ti2++) {
			transpose_pairs(&lanes[mi * LP_ROWS * Y1_S + ti2 * OL], Y1_S, &temp2[ti2 * OLANES], LLN_S, OL_P, OLANES / 2);
		}
	}

	// Sum over alpha, apply A
	for (int mi = 0; mi < SNOVA_o; mi++) {
		matmul2(&G1[mi * R2_P * G1_S], G1_S, abqs->AQ[mi][0], 1, KQ, &lanes[mi * (LANES / 2) * Y1_S], Y1_S, LANES / 2,
		        SNOVA_m1, LP_ROWS * Y1_S, R2_P, SNOVA_l * OL, 0);
	}

	// Apply q1, A and Q2 to whipped F12
	for (int mi = 0; mi < SNOVA_m1; mi++) {
		for (int i1 = 0; i1 < LR_P; i1++) {
			quads_col(&quad[i1 * OL_Q], &whipped_F12[i1 * MOL_S + mi * OL], OL);
		}
		matmul(temp1, RLN_S, quad, OL_Q, 1, abqs->q1A[mi], RLN_S, LR_P, OL_P, SNOVA_r * OLANES, 0);
		apply_Q(temp2, temp1, RLN_S, abqs->Q2[mi], SNOVA_r);
		for (int ti1 = 0; ti1 < SNOVA_r; ti1++) {
			transpose_pairs(&lanes[mi * LP_ROWS * Y2_S + ti1 * OL], Y2_S, &temp2[ti1 * OLANES], RLN_S, OL_P, OLANES / 2);
		}
	}

	// Sum over alpha, apply B
	for (int mi = 0; mi < SNOVA_o; mi++) {
		matmul2(&G2[mi * LR_P * G2_S], G2_S, abqs->BQ[mi][0], 1, KQ, &lanes[mi * (LANES / 2) * Y2_S], Y2_S, LANES / 2,
		        SNOVA_m1, LP_ROWS * Y2_S, LR_P, SNOVA_r * OL, 0);
	}

	// Convert to row pairs of the Gauss matrix. Every store overwrites the excess of the previous one.
#if SNOVA_r % 2 == 0
	// Both nibbles of G1 and G2 are tj2 and tj2 + 1 of the same row of the Gauss matrix, so two rows give two columns.
	const __m256i mask = _mm256_set1_epi8(0xf);
	for (int row = 0; row < OLR; row += 2) {
		uint8_t *dst = &gauss[(row / 2) * GAUSS_S + GAUSS_PAD];
		const uint8_t *g1[2];
		const uint8_t *g2[2];
		for (int i1 = 0; i1 < 2; i1++) {
			const int idx = row + i1 < OLR ? row + i1 : row;
			const int mi = idx / SNOVA_lr;
			const int ti1 = idx % SNOVA_lr / SNOVA_l;
			const int ti2 = idx % SNOVA_l;
			g1[i1] = &G1[(mi * R2_P + ti1 * SNOVA_r / 2) * G1_S + ti2 * OL];
			g2[i1] = &G2[(mi * LR_P + ti2 * SNOVA_r / 2) * G2_S + ti1 * OL];
		}

		for (int p1 = 0; p1 < SNOVA_r / 2; p1++) {
			__m256i x0 = _mm256_xor_si256(LOAD256(g1[0] + p1 * G1_S), LOAD256(g2[0] + p1 * G2_S));
			__m256i x1 = _mm256_setzero_si256();
			if (row + 1 < OLR) {
				x1 = _mm256_xor_si256(LOAD256(g1[1] + p1 * G1_S), LOAD256(g2[1] + p1 * G2_S));
			}
			__m256i even = _mm256_or_si256(_mm256_and_si256(x0, mask), _mm256_andnot_si256(mask, _mm256_slli_epi16(x1, 4)));
			__m256i odd = _mm256_or_si256(_mm256_and_si256(_mm256_srli_epi16(x0, 4), mask), _mm256_andnot_si256(mask, x1));
			STORE256(dst + 2 * p1 * OL, even);
			STORE256(dst + (2 * p1 + 1) * OL, odd);
		}
	}
#else
	for (int row = 0; row < OLR; row += 2) {
		uint8_t *dst = &gauss[(row / 2) * GAUSS_S + GAUSS_PAD];
		for (int tj2 = 0; tj2 < SNOVA_r; tj2++) {
			__m256i x = gauss_elements(G1, G2, row, tj2);
			if (row + 1 < OLR) {
				x = _mm256_or_si256(x, _mm256_slli_epi16(gauss_elements(G1, G2, row + 1, tj2), 4));
			}
			STORE256(dst + tj2 * OL, x);
		}
	}
#endif
}

/**
 * Constant time helpers for Gaussian elimination
 */

// Product in GF(16) of all bytes
GFNI_INLINE __m128i ct_gf_mult(__m128i a, __m128i b) {
	return _mm_gf2p8affine_epi64_epi8(_mm_gf2p8mul_epi8(a, b), _mm256_castsi256_si128(REDUCE_LO), 0);
}

// Inverse in GF(16) of all bytes
GFNI_INLINE __m128i ct_gf_inverse(__m128i a) {
	return _mm_shuffle_epi8(_mm_setr_epi8(0, 1, 9, 14, 13, 11, 7, 6, 15, 2, 12, 5, 10, 4, 3, 8), a);
}

// Returns 0xffffffff if val is zero and 0 otherwise. The asm prevents the compiler from introducing branches.
GFNI_INLINE uint32_t ct_is_zero_mask(uint32_t val) {
	uint32_t mask = ((val | (0 - val)) >> 31) - 1;
#if defined(__GNUC__)
	__asm__("" : "+r"(mask));
#else
	mask ^= SNOVA_CT_ZERO;
#endif
	return mask;
}

// One bit for every non-zero byte
GFNI_INLINE uint32_t ct_non_zero_bits(__m256i x) {
	return ~(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(x, _mm256_setzero_si256()));
}

// Expand bits to bytes 0x00 or 0xff
GFNI_INLINE __m256i ct_expand_bits(uint32_t val) {
	const __m256i idx = _mm256_setr_epi64x(0, 0x0101010101010101ll, 0x0202020202020202ll, 0x0303030303030303ll);
	const __m256i bits = _mm256_set1_epi64x((long long)0x8040201008040201ull);
	__m256i x = _mm256_shuffle_epi8(_mm256_set1_epi32((int)val), idx);
	return _mm256_cmpeq_epi8(_mm256_and_si256(x, bits), bits);
}

/**
 * Set the first row pair to the sum of pivot_quad[j] * gauss[j], and eliminate it from all other row pairs.
 */
GFNI_INLINE void gauss_eliminate(uint8_t *gauss, const uint64_t *pivot_quad, const uint64_t *elim_quad, int num_rows,
                                 int num_vec) {
	__m256i pivot[GAUSS_S / 32];

	for (int k = 0; k < num_vec; k++) {
		pivot[k] = _mm256_setzero_si256();
	}
	for (int j = 0; j < num_rows; j++) {
		__m256i quad = _mm256_set1_epi64x((long long)pivot_quad[j]);
		for (int k = 0; k < num_vec; k++) {
			pivot[k] = _mm256_xor_si256(pivot[k], AFFINE256(LOAD256(gauss + j * GAUSS_S + 32 * k), quad));
		}
	}
	for (int k = 0; k < num_vec; k++) {
		STORE256(gauss + 32 * k, pivot[k]);
	}
	for (int j = 1; j < num_rows; j++) {
		__m256i quad = _mm256_set1_epi64x((long long)elim_quad[j]);
		for (int k = 0; k < num_vec; k++) {
			uint8_t *dst = gauss + j * GAUSS_S + 32 * k;
			STORE256(dst, _mm256_xor_si256(LOAD256(dst), AFFINE256(pivot[k], quad)));
		}
	}
}

// Use a constant num_vec for the usual sizes, such that the compiler can keep the pivot in registers.
#define GAUSS_CASE(n, function, ...)       \
    if (n <= GAUSS_S / 32 && num_vec == n) \
    {                                      \
        function(__VA_ARGS__, n);          \
    }                                      \
    else
#define GAUSS_CASES(function, ...)       \
    GAUSS_CASE(1, function, __VA_ARGS__) \
    GAUSS_CASE(2, function, __VA_ARGS__) \
    GAUSS_CASE(3, function, __VA_ARGS__) \
    GAUSS_CASE(4, function, __VA_ARGS__) \
    GAUSS_CASE(5, function, __VA_ARGS__) \
    GAUSS_CASE(6, function, __VA_ARGS__) \
    {                                    \
        function(__VA_ARGS__, num_vec);  \
    }

/**
 * Gaussian elimination in constant time, two columns at a time. Returns non-zero if the matrix is singular.
 *
 * The selection of the pivots only needs two columns of the matrix. All row operations that are required to obtain an
 * invertible 2 x 2 pivot, and the multiplication by its inverse, are combined to a single quad per row pair.
 */
GFNI_NOINLINE uint32_t gauss_elimination(uint8_t *gauss) {
	alignas(32) uint16_t cols[GAUSS_B * 16] = {0};
	alignas(32) uint64_t pivot_quad[GAUSS_B * 16];
	alignas(32) uint64_t elim_quad[GAUSS_B * 16];
	__m256i rows[GAUSS_B];
	__m256i select0[GAUSS_B];
	__m256i select1[GAUSS_B];
	uint32_t singular = 0;

	for (int i = 0; i < GAUSS_P; i++) {
		const int num_rows = GAUSS_P - i;
		const int num_b = (num_rows + 15) / 16;
		const int col = GAUSS_PAD + 2 * i;
		const int num_vec = GAUSS_S / 32 - col / 32;
		uint8_t *gauss_i = gauss + i * GAUSS_S;

		// Get both columns. In rows[] there is one byte for every row.
		for (int j = 0; j < num_rows; j++) {
			memcpy(&cols[j], gauss_i + j * GAUSS_S + col, 2);
		}
		if (num_rows < GAUSS_P) {
			cols[num_rows] = 0;
		}
		for (int b1 = 0; b1 < num_b; b1++) {
			rows[b1] = transpose_nibbles(LOAD256(&cols[16 * b1]));
		}
		const __m128i row0 = _mm256_castsi256_si128(rows[0]);
		const __m128i row1 = _mm_srli_epi16(row0, 8);
		const __m128i mask = _mm_set1_epi8(0xf);

		// If the first column is zero in row 0, add the first row that has a non-zero value.
		uint32_t done = ~ct_is_zero_mask((uint32_t)_mm_cvtsi128_si32(row0) & 0xf);
		__m256i sum = _mm256_setzero_si256();
		for (int b1 = 0; b1 < num_b; b1++) {
			uint32_t bits = ct_non_zero_bits(ROW_EVEN(rows[b1]));
			if (b1 == 0) {
				bits &= ~1u;
			}
			select0[b1] = ct_expand_bits(bits & (0 - bits) & ~done);
			sum = _mm256_xor_si256(sum, _mm256_and_si256(rows[b1], select0[b1]));
			done |= ~ct_is_zero_mask(bits);
		}
		const __m128i pivot0 = _mm_xor_si128(row0, sum_bytes(sum));
		const __m128i a = _mm_and_si128(pivot0, mask);
		const __m128i b = _mm_and_si128(_mm_srli_epi16(pivot0, 4), mask);

		// Same for the second column and row 1, after elimination of the first column.
		const __m256i ratio = _mm256_broadcastb_epi8(ct_gf_mult(b, ct_gf_inverse(a)));
		sum = _mm256_setzero_si256();
		for (int b1 = 0; b1 < num_b; b1++) {
			__m256i x = AFFINE256(_mm256_gf2p8mul_epi8(ROW_EVEN(rows[b1]), ratio), REDUCE_LO);
			uint32_t bits = ct_non_zero_bits(_mm256_xor_si256(x, ROW_ODD(rows[b1])));
			if (b1 == 0) {
				done = ~ct_is_zero_mask(bits & 2);
				bits &= ~3u;
			}
			select1[b1] = ct_expand_bits(bits & (0 - bits) & ~done);
			sum = _mm256_xor_si256(sum, _mm256_and_si256(rows[b1], select1[b1]));
			done |= ~ct_is_zero_mask(bits);
		}
		const __m128i pivot1 = _mm_xor_si128(row1, sum_bytes(sum));
		const __m128i c = _mm_and_si128(pivot1, mask);
		const __m128i d = _mm_and_si128(_mm_srli_epi16(pivot1, 4), mask);

		// Invert the 2 x 2 pivot (a b ; c d)
		const __m128i det = _mm_xor_si128(ct_gf_mult(a, d), ct_gf_mult(b, c));
		const __m128i det_inv = _mm_broadcastb_epi8(ct_gf_inverse(det));
		const __m128i ca = _mm_unpacklo_epi8(c, a);
		const __m128i db = _mm_unpacklo_epi8(d, b);
		const __m128i cadb = ct_gf_mult(_mm_unpacklo_epi16(ca, db), det_inv);
		const __m128i nibbles = _mm_maddubs_epi16(cadb, _mm_set1_epi16(0x1001));
		const __m256i inverse = quad1(_mm_packus_epi16(nibbles, nibbles));
		singular |= ct_is_zero_mask((uint32_t)_mm_cvtsi128_si32(det) & 0xf);

		for (int b1 = 0; b1 < num_b; b1++) {
			__m256i x = _mm256_or_si256(_mm256_and_si256(select0[b1], _mm256_set1_epi8(0x01)),
			                            _mm256_and_si256(select1[b1], _mm256_set1_epi8(0x10)));
			if (b1 == 0) {
				x = _mm256_or_si256(x, _mm256_setr_epi32(0x1001, 0, 0, 0, 0, 0, 0, 0));
			}
			quads16(&pivot_quad[16 * b1], transpose_nibbles(AFFINE256(x, inverse)));
			quads16(&elim_quad[16 * b1], rows[b1]);
		}

		GAUSS_CASES(gauss_eliminate, gauss_i + col / 32 * 32, pivot_quad, elim_quad, num_rows)
	}

	return singular;
}

/**
 * Last step of Gaussian elimination
 */
GFNI_NOINLINE void back_substitution(uint8_t *solution, const uint8_t *gauss) {
	// The right hand side is the column that is multiplied by 1.
	alignas(32) uint8_t sol[GAUSS_S] = {0};
	sol[GAUSS_S - 1] = 1;

	for (int i = GAUSS_P - 1; i >= 0; i--) {
		const int col = GAUSS_PAD + 2 * i;
		__m256i even = _mm256_setzero_si256();
		__m256i odd = _mm256_setzero_si256();
		for (int k = col / 32 * 32; k < GAUSS_S; k += 32) {
			__m256i row = LOAD256(gauss + i * GAUSS_S + k);
			__m256i x = LOAD256(sol + k);
			even = _mm256_xor_si256(even, _mm256_gf2p8mul_epi8(ROW_EVEN(row), x));
			odd = _mm256_xor_si256(odd, _mm256_gf2p8mul_epi8(ROW_ODD(row), x));
		}
		const uint32_t val0 = (uint32_t)_mm_cvtsi128_si32(sum_bytes(even)) & 0xff;
		const uint32_t val1 = (uint32_t)_mm_cvtsi128_si32(sum_bytes(odd)) & 0xff;
		sol[col] = gfni_cleanup(val0);
		sol[col + 1] = gfni_cleanup(val1);
	}

	// Restore the order of the columns, see gen_gauss_matrix
	for (int idx = 0; idx < SNOVA_o; idx++)
		for (int tj1 = 0; tj1 < SNOVA_l; tj1++)
			for (int tj2 = 0; tj2 < SNOVA_r; tj2++) {
				solution[idx * SNOVA_lr + tj1 * SNOVA_r + tj2] = sol[GAUSS_PAD + tj2 * OL + idx * SNOVA_l + tj1];
			}
}

/**
 * Establish signature using T12
 */
GFNI_NOINLINE void apply_T12(uint8_t *signature_in_GF, const uint8_t *vinegar_in_GF, const uint8_t *T12,
                             const uint8_t *solution) {
	alignas(32) uint64_t quad[VL_P * OL_Q];
	alignas(32) uint8_t sol[OL_P * 32] = {0};
	alignas(32) uint8_t sum[VL_P * 32];

	for (int i1 = 0; i1 < OL; i1++)
		for (int j1 = 0; j1 < SNOVA_r; j1++) {
			sol[(i1 / 2) * 32 + j1] |= solution[i1 * SNOVA_r + j1] << (4 * (i1 & 1));
		}
	for (int i1 = 0; i1 < VL_P; i1++) {
		quads_row(&quad[i1 * OL_Q], &T12[i1 * OL_S], OL);
	}
	matmul(sum, 32, quad, 1, OL_Q, sol, 32, OL_P, VL_P, SNOVA_r, 0);

	// Only the first r bytes are valid.
	for (int i1 = 0; i1 < VL; i1++) {
		uint64_t val = (load64(&sum[(i1 / 2) * 32]) >> (4 * (i1 & 1))) & 0x0f0f0f0f0f0f0f0full;
		store64(signature_in_GF + i1 * SNOVA_r, load64(vinegar_in_GF + i1 * SNOVA_r) ^ val);
	}
}

/**
 * Optimized version of Sign. Deterministic using the salt provided
 */
GFNI_NOINLINE int gfni_sign(const expanded_SK *skx_in, uint8_t *sig, const uint8_t *digest, const size_t len_digest,
                            const uint8_t *salt) {
	const gfni_SK *skx = (const gfni_SK *)skx_in;
	const gfni_abq_t *abq = &fixed_abq_tab;
	const gfni_abq_sign_t *abqs = &fixed_abq_sign_tab;

	// Calculate message hash of size o * l * r
	uint8_t hash_in_GF16[GF16_HASH];
	uint8_t sign_hashb[BYTES_HASH];

	hash_combined(sign_hashb, digest, len_digest, skx->pk_id, salt);
	convert_bytes_to_GF(hash_in_GF16, sign_hashb, GF16_HASH);

	/**
	 * All variables that may contain secrets
	 */
	uint8_t vinegar_in_byte[NUM_GEN_SEC_BYTES];
	uint8_t vinegar_in_GF[SNOVA_v * SNOVA_lr + 16] = {0};
	uint8_t Fvv_in_GF16[OLR];
	uint8_t solution[OLR];
	shake_t v_instance;

	alignas(32) uint8_t whipped_sig[VL_P * LR_S];
	alignas(32) uint64_t whipped_quad[VL_P * LR_Q];
	alignas(32) uint8_t sum_t1[SNOVA_m1 * LR_P * LR_S];
	alignas(32) uint8_t gauss[GAUSS_P * GAUSS_S + 32];

	uint8_t signature_in_GF[SNOVA_n * SNOVA_lr + 16];
	uint8_t num_sign = 0;
	uint32_t flag_redo;
	int res = 0;

	do {
		num_sign++;
		if (num_sign == 255) {
			// Probability of getting here is about q^{-254}
			res = -1;
			break;
		}

		// generate the vinegar value
		shake256_init(&v_instance);
		shake_absorb(&v_instance, skx->sk_seed, SEED_LENGTH_PRIVATE);
		shake_absorb(&v_instance, digest, len_digest);
		shake_absorb(&v_instance, salt, BYTES_SALT);
		shake_absorb(&v_instance, &num_sign, 1);
		shake_finalize(&v_instance);
		shake_squeeze(vinegar_in_byte, NUM_GEN_SEC_BYTES, &v_instance);
		convert_bytes_to_GF(vinegar_in_GF, vinegar_in_byte, SNOVA_v * SNOVA_lr);

		// Evaluate whipped central map
		whip_signature(whipped_sig, whipped_quad, vinegar_in_GF, SNOVA_v);
		eval_central_map_sign(sum_t1, skx->P11, whipped_sig, whipped_quad);
		apply_ABQ(Fvv_in_GF16, sum_t1, abq);

		// Set up the Gauss matrix. The last column of a row pair is set last.
		gen_gauss_matrix(gauss, skx, whipped_quad, abq, abqs);
		for (int i1 = 0; i1 < GAUSS_P; i1++) {
			uint8_t val = hash_in_GF16[2 * i1] ^ Fvv_in_GF16[2 * i1];
#if (SNOVA_o * SNOVA_l * SNOVA_r) & 1
			// Add one row and one column of the identity matrix
			gauss[i1 * GAUSS_S + GAUSS_S - 3] = (i1 == GAUSS_P - 1) ? 0x10 : 0;
			if (i1 < GAUSS_P - 1)
#endif
				val |= (hash_in_GF16[2 * i1 + 1] ^ Fvv_in_GF16[2 * i1 + 1]) << 4;
			gauss[i1 * GAUSS_S + GAUSS_S - 1] = val;
		}

		flag_redo = gauss_elimination(gauss);
	} while (flag_redo);

	if (res) {
		memset(sig, 0, BYTES_SIGNATURE);
	} else {
		back_substitution(solution, gauss);
		apply_T12(signature_in_GF, vinegar_in_GF, skx->T12, solution);
		memcpy(signature_in_GF + SNOVA_v * SNOVA_lr, solution, OLR);

		compress_gf(sig, signature_in_GF, SNOVA_n * SNOVA_lr);
		memcpy(sig + BYTES_SIGNATURE - BYTES_SALT, salt, BYTES_SALT);
	}

	return res;
}

#define STACK_ABQ (8 * LR_P * LR_Q + LR_P * LLN_S + SNOVA_lr * OLANES_S)
#define STACK_GEN_GAUSS                                                                            \
    (2 * LR_P * MOL_S + 8 * LR_P * OL_Q + 2 * OL_P * RLN_S + SNOVA_m1 * LP_ROWS * Y_S + SNOVA_o * R2_P * G1_S + \
     SNOVA_o * LR_P * G2_S + 64)
#define STACK_SOLVE (GAUSS_B * (32 + 2 * 128 + 3 * 32) + 2 * GAUSS_S + 8 * VL_P * OL_Q + 32 * (OL_P + VL_P))
// The stages of sign are not inlined, so only the largest one counts. STACK_FRAME is for the rest of their stack frame.
#define STACK_MAX(a, b) ((a) > (b) ? (a) : (b))
#define STACK_FRAME 4096
#define STACK_STAGES STACK_MAX(STACK_MAX(STACK_CENTRAL, STACK_ABQ), STACK_MAX(STACK_GEN_GAUSS, STACK_SOLVE))
#define STACK_SIGN                                                                                                  \
    (STACK_STAGES + STACK_FRAME + 3 * SNOVA_n * SNOVA_lr + 4 * OLR + sizeof(shake_t) + VL_P * LR_S + 8 * VL_P * LR_Q + \
     SNOVA_m1 * LR_P * LR_S + GAUSS_P * GAUSS_S)

DEFINE_CLEAR_STACK(clear_stack_sign, STACK_SIGN)

int SNOVA_NAMESPACE(sign)(const expanded_SK *skx_in, uint8_t *sig, const uint8_t *digest, const size_t len_digest,
                          const uint8_t *salt) {
	int res = gfni_sign(skx_in, sig, digest, len_digest, salt);
	clear_stack_sign();
	return res;
}

/**
 * PK expansion.
 */
int SNOVA_NAMESPACE(pk_expand)(expanded_PK *pkx_out, const uint8_t *pk) {
	gfni_PK *pkx = (gfni_PK *)pkx_out;

	shake256(pkx->pk_id, BYTES_PK_HASH, pk, BYTES_PK);

	/**
	 * Create P matrix
	 */
	alignas(32) uint8_t pub[PUB_BYTES];
	uint8_t P22[BYTES_PK - SEED_LENGTH_PUBLIC + PUB_PAD];

	snova_pk_expand(pub, NUM_GEN_PUB_BYTES, pk, SEED_LENGTH_PUBLIC);
	memcpy(P22, pk + SEED_LENGTH_PUBLIC, BYTES_PK - SEED_LENGTH_PUBLIC);
	pack_P(pkx->P, pub, P22);

	return 0;
}

/**
 * Optimized version of verify.
 */
int SNOVA_NAMESPACE(verify)(const expanded_PK *pkx_in, const uint8_t *sig, const uint8_t *digest, const size_t len_digest) {
	const gfni_PK *pkx = (const gfni_PK *)pkx_in;
	const gfni_abq_t *abq = &fixed_abq_tab;

	uint8_t signature_in_GF[NUMGF_SIGNATURE + 16];
	convert_bytes_to_GF(signature_in_GF, sig, NUMGF_SIGNATURE);

	/**
	 * Evaluate whipped central map
	 */
	alignas(32) uint8_t whipped_sig[NL_P * LR_S];
	alignas(32) uint64_t whipped_quad[NL_P * LR_Q];
	alignas(32) uint8_t sum_t0[LR_P * MNL_S];
	alignas(32) uint8_t sum_t1[SNOVA_m1 * LR_P * LR_S];
	alignas(32) uint64_t quad[LR_P * NL_Q];
	uint8_t hash_in_GF[OLR];

	whip_signature(whipped_sig, whipped_quad, signature_in_GF, SNOVA_n);
	eval_central_map(sum_t1, sum_t0, quad, pkx->P, MNL_S, whipped_sig, whipped_quad, NL);
	apply_ABQ(hash_in_GF, sum_t1, abq);

	/**
	 * Check hashes
	 */
	uint8_t signed_bytes[BYTES_HASH];
	uint8_t signed_gf[GF16_HASH] = {0};
	const uint8_t *salt = sig + BYTES_SIGNATURE - BYTES_SALT;

	hash_combined(signed_bytes, digest, len_digest, pkx->pk_id, salt);
	convert_bytes_to_GF(signed_gf, signed_bytes, GF16_HASH);

	return memcmp(hash_in_GF, signed_gf, GF16_HASH) ? -1 : 0;
}
