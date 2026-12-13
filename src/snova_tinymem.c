// SPDX-License-Identifier: MIT

/**
 * Aggressively reduced memory implementation.
 *
 * Note that `sig` is used as scratch space by sign and must not overlap with any of the inputs.
 *
 * This implementation is based on code written by the authors, which was then optimized with the assistance of Claude Code.
 *
 * Copyright (c) 2026 SNOVA TEAM
 */

#include <stdint.h>
#include <string.h>

#include "snova.h"
#include "abq_snova.h"

#if defined(__GNUC__) || defined(__clang__)
#define SNOVA_NOINLINE __attribute__((noinline))
#elif defined(_MSC_VER)
#define SNOVA_NOINLINE __declspec(noinline)
#else
#define SNOVA_NOINLINE
#endif

/**
 * Utilities
 */

void snova_secure_clear(void *ptr, size_t len);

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

/**
 * SHAKE256, using a compact in-place Keccak permutation
 */

#define ROL64(a, offset) (((a) << (offset)) ^ ((a) >> (64 - (offset))))

static SNOVA_NOINLINE void keccak_permute(uint64_t *state) {
	static const uint64_t round_constants[24] = {
		0x0000000000000001ULL, 0x0000000000008082ULL, 0x800000000000808aULL, 0x8000000080008000ULL, 0x000000000000808bULL,
		0x0000000080000001ULL, 0x8000000080008081ULL, 0x8000000000008009ULL, 0x000000000000008aULL, 0x0000000000000088ULL,
		0x0000000080008009ULL, 0x000000008000000aULL, 0x000000008000808bULL, 0x800000000000008bULL, 0x8000000000008089ULL,
		0x8000000000008003ULL, 0x8000000000008002ULL, 0x8000000000000080ULL, 0x000000000000800aULL, 0x800000008000000aULL,
		0x8000000080008081ULL, 0x8000000000008080ULL, 0x0000000080000001ULL, 0x8000000080008008ULL
	};
	static const uint8_t rho[24] = {1, 3, 6, 10, 15, 21, 28, 36, 45, 55, 2, 14, 27, 41, 56, 8, 25, 43, 62, 18, 39, 61, 20, 44};
	static const uint8_t pi[24] = {10, 7, 11, 17, 18, 3, 5, 16, 8, 21, 24, 4, 15, 23, 19, 13, 12, 2, 20, 14, 22, 9, 6, 1};

	uint64_t bc[5];
	uint64_t t;

	for (int round = 0; round < 24; round++) {
		// Theta
		for (int i = 0; i < 5; i++) {
			bc[i] = state[i] ^ state[i + 5] ^ state[i + 10] ^ state[i + 15] ^ state[i + 20];
		}
		for (int i = 0; i < 5; i++) {
			t = bc[(i + 4) % 5] ^ ROL64(bc[(i + 1) % 5], 1);
			for (int j = 0; j < 25; j += 5) {
				state[j + i] ^= t;
			}
		}

		// Rho and pi
		t = state[1];
		for (int i = 0; i < 24; i++) {
			bc[0] = state[pi[i]];
			state[pi[i]] = ROL64(t, rho[i]);
			t = bc[0];
		}

		// Chi
		for (int j = 0; j < 25; j += 5) {
			for (int i = 0; i < 5; i++) {
				bc[i] = state[j + i];
			}
			for (int i = 0; i < 5; i++) {
				state[j + i] ^= ~bc[(i + 1) % 5] & bc[(i + 2) % 5];
			}
		}

		// Iota
		state[0] ^= round_constants[round];
	}
}

#define xor_state_byte(state, idx, val) (state)[(idx) / 8] ^= (uint64_t)(val) << (8 * ((idx) % 8))
#define get_state_byte(state, idx) ((uint8_t)((state)[(idx) / 8] >> (8 * ((idx) % 8))))

#define SHAKE256_RATE 136

typedef struct {
	uint64_t state[25];
	uint32_t pos;
} shake256_t;

static void shake256_absorb(shake256_t *instance, const uint8_t *in, size_t inlen) {
	for (size_t i = 0; i < inlen; i++) {
		xor_state_byte(instance->state, instance->pos, in[i]);
		instance->pos++;
		if (instance->pos == SHAKE256_RATE) {
			keccak_permute(instance->state);
			instance->pos = 0;
		}
	}
}

/**
 * Pad, squeeze and clear the instance. Can be called only once.
 */
static void shake256_final(uint8_t *out, size_t outlen, shake256_t *instance) {
	xor_state_byte(instance->state, instance->pos, 0x1F);
	xor_state_byte(instance->state, SHAKE256_RATE - 1, 0x80);

	for (size_t i = 0; i < outlen; i++) {
		if (i % SHAKE256_RATE == 0) {
			keccak_permute(instance->state);
		}
		out[i] = get_state_byte(instance->state, i % SHAKE256_RATE);
	}

	snova_secure_clear(instance, sizeof(*instance));
}

// Also used by sign.c
void shake256(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen);

SNOVA_NOINLINE void shake256(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen) {
	shake256_t instance = {0};
	shake256_absorb(&instance, in, inlen);
	shake256_final(out, outlen, &instance);
}

/**
 * SNOVA public key expander.
 *
 * Holds a single XOF block. Only processes public data. The seed is not copied and must remain valid.
 */

#if defined(AESCTR)

#if defined(USE_OPENSSL) || (__AVX2__ && __AES__)

// Use the hardware accelerated AES of aes.c
void AES128_ECB(const unsigned char *key, const uint8_t *input, unsigned char *output, size_t num);

#define PKX_BLOCK_BYTES 64

static void pkx_aes_ctr(uint8_t *out, const uint8_t *key, uint32_t block) {
	uint8_t ctr[PKX_BLOCK_BYTES] = {0};

	for (int i = 0; i < PKX_BLOCK_BYTES / 16; i++) {
		uint32_t block_i = block * (PKX_BLOCK_BYTES / 16) + i;
		for (int j = 0; j < 4; j++) {
			ctr[i * 16 + 15 - j] = (block_i >> (8 * j)) & 0xff;
		}
	}
	AES128_ECB(key, ctr, out, PKX_BLOCK_BYTES);
}

#else

/**
 * Compact AES-128 with on-the-fly key schedule. The portable version in aes.c needs about 1kB of RAM.
 *
 * This version uses table lookups and is NOT constant time. It must only be used to expand the public seed.
 */
#define PKX_BLOCK_BYTES 16

static const uint8_t aes_sbox[256] = {
	0x63, 0x7c, 0x77, 0x7b, 0xf2, 0x6b, 0x6f, 0xc5, 0x30, 0x01, 0x67, 0x2b, 0xfe, 0xd7, 0xab, 0x76,
	0xca, 0x82, 0xc9, 0x7d, 0xfa, 0x59, 0x47, 0xf0, 0xad, 0xd4, 0xa2, 0xaf, 0x9c, 0xa4, 0x72, 0xc0,
	0xb7, 0xfd, 0x93, 0x26, 0x36, 0x3f, 0xf7, 0xcc, 0x34, 0xa5, 0xe5, 0xf1, 0x71, 0xd8, 0x31, 0x15,
	0x04, 0xc7, 0x23, 0xc3, 0x18, 0x96, 0x05, 0x9a, 0x07, 0x12, 0x80, 0xe2, 0xeb, 0x27, 0xb2, 0x75,
	0x09, 0x83, 0x2c, 0x1a, 0x1b, 0x6e, 0x5a, 0xa0, 0x52, 0x3b, 0xd6, 0xb3, 0x29, 0xe3, 0x2f, 0x84,
	0x53, 0xd1, 0x00, 0xed, 0x20, 0xfc, 0xb1, 0x5b, 0x6a, 0xcb, 0xbe, 0x39, 0x4a, 0x4c, 0x58, 0xcf,
	0xd0, 0xef, 0xaa, 0xfb, 0x43, 0x4d, 0x33, 0x85, 0x45, 0xf9, 0x02, 0x7f, 0x50, 0x3c, 0x9f, 0xa8,
	0x51, 0xa3, 0x40, 0x8f, 0x92, 0x9d, 0x38, 0xf5, 0xbc, 0xb6, 0xda, 0x21, 0x10, 0xff, 0xf3, 0xd2,
	0xcd, 0x0c, 0x13, 0xec, 0x5f, 0x97, 0x44, 0x17, 0xc4, 0xa7, 0x7e, 0x3d, 0x64, 0x5d, 0x19, 0x73,
	0x60, 0x81, 0x4f, 0xdc, 0x22, 0x2a, 0x90, 0x88, 0x46, 0xee, 0xb8, 0x14, 0xde, 0x5e, 0x0b, 0xdb,
	0xe0, 0x32, 0x3a, 0x0a, 0x49, 0x06, 0x24, 0x5c, 0xc2, 0xd3, 0xac, 0x62, 0x91, 0x95, 0xe4, 0x79,
	0xe7, 0xc8, 0x37, 0x6d, 0x8d, 0xd5, 0x4e, 0xa9, 0x6c, 0x56, 0xf4, 0xea, 0x65, 0x7a, 0xae, 0x08,
	0xba, 0x78, 0x25, 0x2e, 0x1c, 0xa6, 0xb4, 0xc6, 0xe8, 0xdd, 0x74, 0x1f, 0x4b, 0xbd, 0x8b, 0x8a,
	0x70, 0x3e, 0xb5, 0x66, 0x48, 0x03, 0xf6, 0x0e, 0x61, 0x35, 0x57, 0xb9, 0x86, 0xc1, 0x1d, 0x9e,
	0xe1, 0xf8, 0x98, 0x11, 0x69, 0xd9, 0x8e, 0x94, 0x9b, 0x1e, 0x87, 0xe9, 0xce, 0x55, 0x28, 0xdf,
	0x8c, 0xa1, 0x89, 0x0d, 0xbf, 0xe6, 0x42, 0x68, 0x41, 0x99, 0x2d, 0x0f, 0xb0, 0x54, 0xbb, 0x16
};

#define aes_xtime(x) ((uint8_t)(((x) << 1) ^ (((x) >> 7) * 0x1b)))

static void pkx_aes_ctr(uint8_t *out, const uint8_t *key, uint32_t block) {
	uint8_t rk[16];
	uint8_t rcon = 1;

	memcpy(rk, key, 16);
	memcpy(out, key, 16);
	for (int j = 0; j < 4; j++) {
		out[15 - j] ^= (block >> (8 * j)) & 0xff;
	}

	for (int round = 1; round <= 10; round++) {
		uint8_t t;

		// SubBytes
		for (int i = 0; i < 16; i++) {
			out[i] = aes_sbox[out[i]];
		}

		// ShiftRows
		t = out[1];
		out[1] = out[5];
		out[5] = out[9];
		out[9] = out[13];
		out[13] = t;
		t = out[2];
		out[2] = out[10];
		out[10] = t;
		t = out[6];
		out[6] = out[14];
		out[14] = t;
		t = out[15];
		out[15] = out[11];
		out[11] = out[7];
		out[7] = out[3];
		out[3] = t;

		// MixColumns
		if (round < 10) {
			for (int i = 0; i < 16; i += 4) {
				uint8_t first = out[i];
				uint8_t all = out[i] ^ out[i + 1] ^ out[i + 2] ^ out[i + 3];
				for (int j = 0; j < 4; j++) {
					t = out[i + j] ^ (j < 3 ? out[i + j + 1] : first);
					out[i + j] ^= all ^ aes_xtime(t);
				}
			}
		}

		// Next round key
		for (int i = 0; i < 4; i++) {
			rk[i] ^= aes_sbox[rk[12 + (i + 1) % 4]];
		}
		rk[0] ^= rcon;
		rcon = aes_xtime(rcon);
		for (int i = 4; i < 16; i++) {
			rk[i] ^= rk[i - 4];
		}

		// AddRoundKey
		for (int i = 0; i < 16; i++) {
			out[i] ^= rk[i];
		}
	}
}

#endif

typedef struct {
	const uint8_t *seed;
	uint32_t block;
	uint32_t pos;
	uint8_t state[PKX_BLOCK_BYTES];
} pkx_t;

#define pkx_get_byte(instance, idx) ((instance)->state[idx])

static SNOVA_NOINLINE void pkx_next_block(pkx_t *instance) {
	pkx_aes_ctr(instance->state, instance->seed, instance->block);
	instance->block++;
	instance->pos = 0;
}

#else

// SHAKE128 in counter mode
#define PKX_BLOCK_BYTES 168

typedef struct {
	const uint8_t *seed;
	uint32_t block;
	uint32_t pos;
	uint64_t state[25];
} pkx_t;

#define pkx_get_byte(instance, idx) get_state_byte((instance)->state, idx)

static SNOVA_NOINLINE void pkx_next_block(pkx_t *instance) {
	memset(instance->state, 0, sizeof(instance->state));
	for (int i = 0; i < SEED_LENGTH_PUBLIC; i++) {
		xor_state_byte(instance->state, i, instance->seed[i]);
	}
	instance->state[SEED_LENGTH_PUBLIC / 8] = instance->block;
	xor_state_byte(instance->state, SEED_LENGTH_PUBLIC + 8, 0x1F);
	xor_state_byte(instance->state, PKX_BLOCK_BYTES - 1, 0x80);

	keccak_permute(instance->state);
	instance->block++;
	instance->pos = 0;
}

#endif

/**
 * Move to the element with the given index in the stream
 */
static void pkx_goto(pkx_t *instance, uint32_t index) {
	instance->block = index / (2 * PKX_BLOCK_BYTES);
	pkx_next_block(instance);
	instance->pos = index % (2 * PKX_BLOCK_BYTES);
}

static void pkx_init(pkx_t *instance, const uint8_t *seed) {
	instance->seed = seed;
	pkx_goto(instance, 0);
}

/**
 * Position the expander at the start of the P11, P12 or P21 data for index mi.
 */
#define pkx_goto_P11(instance, mi) pkx_goto(instance, (mi) * SNOVA_v * SNOVA_v * SNOVA_l2)
#define pkx_goto_P12(instance, mi) pkx_goto(instance, (SNOVA_m1 * SNOVA_v + (mi) * SNOVA_o) * SNOVA_v * SNOVA_l2)
#define pkx_goto_P21(instance, mi) pkx_goto(instance, (SNOVA_m1 * SNOVA_n + (mi) * SNOVA_o) * SNOVA_v * SNOVA_l2)

/**
 * GF(16) utilities
 */
#define gf16_expand(a) (((a) | ((a) << 3) | ((a) << 6) | ((a) << 9)) & 0x1111)
#define gf16_compress(a) (((a) & 0xf) ^ (((a) >> 3) & 0xe) ^ (((a) >> 6) & 0xe) ^ (((a) >> 7) & 0x1) ^ (((a) >> 9) & 0xe) ^ (((a) >> 10) & 0x3) ^ (((a) >> 12) & 0xe) ^ (((a) >> 13) & 0x7))

static inline uint16_t gf16_reduce(uint16_t val) {
	uint16_t res = gf16_compress(val);
	return gf16_expand(res);
}

// Access to packed arrays
static inline uint16_t get_gf(const uint8_t *packed, size_t idx) {
	return (packed[idx / 2] >> (4 * (idx & 1))) & 0xf;
}

static inline void add_gf(uint8_t *packed, size_t idx, uint16_t val) {
	packed[idx / 2] ^= val << (4 * (idx & 1));
}

/**
 * Get the next l x l matrix of the public key, in expanded form
 */
static SNOVA_NOINLINE void pkx_get_matrix(uint16_t *P, pkx_t *instance) {
	for (int i1 = 0; i1 < SNOVA_l2; i1++) {
		if (instance->pos == 2 * PKX_BLOCK_BYTES) {
			pkx_next_block(instance);
		}
		uint16_t val = (pkx_get_byte(instance, instance->pos / 2) >> (4 * (instance->pos & 1))) & 0xf;
		P[i1] = gf16_expand(val);
		instance->pos++;
	}
}

/**
 * T12, stored as packed coefficients
 */
#define BYTES_T12 ((SNOVA_o * SNOVA_v * SNOVA_l + 1) / 2)

#define expand_T12(T12, sk_seed) shake256(T12, BYTES_T12, sk_seed, SEED_LENGTH_PRIVATE)

/**
 * Get block (nv, no) of T12. Note that this is a symmetric matrix.
 */
static inline void get_T12(uint8_t *block, const uint8_t *T12, int nv, int no) {
	for (int i1 = 0; i1 < SNOVA_l2; i1++) {
		uint16_t sum = 0;
		for (int k1 = 0; k1 < SNOVA_l; k1++) {
			sum ^= get_gf(T12, (nv * SNOVA_o + no) * SNOVA_l + k1) * gf_Sx[k1 * SNOVA_l2 + i1];
		}
		block[i1] = gf16_compress(sum);
	}
}

/**
 * F12 += P * T12, for a single block P. Uses the buffer T of the caller, so that this needs to be cleared only once.
 */
static SNOVA_NOINLINE void add_P_T12(uint16_t *F12, uint8_t *T, const uint16_t *P, const uint8_t *T12, int nv) {
	for (int no = 0; no < SNOVA_o; no++) {
		get_T12(T, T12, nv, no);
		for (int i1 = 0; i1 < SNOVA_l; i1++)
			for (int k1 = 0; k1 < SNOVA_l; k1++)
				for (int j1 = 0; j1 < SNOVA_l; j1++) {
					F12[no * SNOVA_l2 + i1 * SNOVA_l + j1] ^= T[k1 * SNOVA_l + j1] * P[i1 * SNOVA_l + k1];
				}
	}
}

static SNOVA_NOINLINE void hash_combined(uint8_t *hash_out, const uint8_t *digest, size_t len_digest, const uint8_t *pk_id,
        const uint8_t *salt) {
	shake256_t instance = {0};
	shake256_absorb(&instance, pk_id, BYTES_PK_HASH);
	shake256_absorb(&instance, digest, len_digest);
	shake256_absorb(&instance, salt, BYTES_SALT);
	shake256_final(hash_out, BYTES_HASH, &instance);
}

/**
 * Genkey
 */

/**
 * P22 += T * Y for a single block of packed P22, starting at index idx
 */
static inline void add_P22(uint8_t *P22, size_t idx, const uint8_t *T, const uint16_t *Y) {
	for (int i1 = 0; i1 < SNOVA_l; i1++)
		for (int j1 = 0; j1 < SNOVA_l; j1++) {
			uint16_t sum = 0;
			for (int k1 = 0; k1 < SNOVA_l; k1++) {
				sum ^= T[i1 * SNOVA_l + k1] * Y[k1 * SNOVA_l + j1];
			}
			add_gf(P22, idx + i1 * SNOVA_l + j1, gf16_compress(sum));
		}
}

/**
 * Calculate P22 = T12^t * (P11 * T12 + P12) + P21 * T12. Uses the public key as accumulator.
 */
static SNOVA_NOINLINE void calc_P22(uint8_t *P22, const uint8_t *T12, const uint8_t *pk_seed) {
	uint16_t F12[SNOVA_o * SNOVA_l2];
	uint16_t P[SNOVA_l2];
	uint8_t T[SNOVA_l2];
	pkx_t pkx;

	memset(P22, 0, BYTES_GF(NUMGF_PK));
	pkx_init(&pkx, pk_seed);

	for (int mi = 0; mi < SNOVA_m1; mi++) {
		size_t base = (size_t)mi * SNOVA_o * SNOVA_o * SNOVA_l2;

		// T12^t * P11 * T12
		pkx_goto_P11(&pkx, mi);
		for (int nj = 0; nj < SNOVA_v; nj++) {
			memset(F12, 0, sizeof(F12));
			for (int nk = 0; nk < SNOVA_v; nk++) {
				pkx_get_matrix(P, &pkx);
				add_P_T12(F12, T, P, T12, nk);
			}

			for (int i1 = 0; i1 < SNOVA_o * SNOVA_l2; i1++) {
				F12[i1] = gf16_reduce(F12[i1]);
			}

			for (int nk = 0; nk < SNOVA_o; nk++) {
				get_T12(T, T12, nj, nk);
				for (int ni = 0; ni < SNOVA_o; ni++) {
					add_P22(P22, base + (nk * SNOVA_o + ni) * SNOVA_l2, T, &F12[ni * SNOVA_l2]);
				}
			}
		}

		// T12^t * P12
		pkx_goto_P12(&pkx, mi);
		for (int nj = 0; nj < SNOVA_v; nj++)
			for (int ni = 0; ni < SNOVA_o; ni++) {
				pkx_get_matrix(P, &pkx);
				for (int nk = 0; nk < SNOVA_o; nk++) {
					get_T12(T, T12, nj, nk);
					add_P22(P22, base + (nk * SNOVA_o + ni) * SNOVA_l2, T, P);
				}
			}

		// P21 * T12
		pkx_goto_P21(&pkx, mi);
		for (int nk = 0; nk < SNOVA_o; nk++) {
			memset(F12, 0, sizeof(F12));
			for (int nj = 0; nj < SNOVA_v; nj++) {
				pkx_get_matrix(P, &pkx);
				add_P_T12(F12, T, P, T12, nj);
			}
			for (int i1 = 0; i1 < SNOVA_o * SNOVA_l2; i1++) {
				add_gf(P22, base + nk * SNOVA_o * SNOVA_l2 + i1, gf16_compress(F12[i1]));
			}
		}
	}
}

/**
 * Aggressively reduced memory version of genkey.
 */
int SNOVA_NAMESPACE(genkeys)(uint8_t *pk, uint8_t *sk, const uint8_t *seed) {
	uint8_t T12[BYTES_T12];

	expand_T12(T12, seed + SEED_LENGTH_PUBLIC);
	calc_P22(pk + SEED_LENGTH_PUBLIC, T12, seed);

	/**
	 * Output public and secret keys
	 */
	memcpy(pk, seed, SEED_LENGTH_PUBLIC);
	memcpy(sk, seed, SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE);

	shake256(sk + SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE, BYTES_PK_HASH, pk, BYTES_PK);

	return 0;
}

/**
 * Evaluation of the public map. Shared by sign and verify
 */

// Size in bytes of the packed (l * r) x (l * r) matrix of whipped quadratic forms
#define BYTES_WHIPPED_F ((SNOVA_lr * SNOVA_lr + 1) / 2)

/**
 * Calculate the l x (l * r) matrix ( S^0 * X | S^1 * X | .. ) with X block idx of the packed signature.
 */
static SNOVA_NOINLINE void whip_sig(uint8_t *whipped, const uint8_t *sig, int idx) {
	// S^0 is the identity
	for (int i1 = 0; i1 < SNOVA_l; i1++)
		for (int j1 = 0; j1 < SNOVA_r; j1++) {
			whipped[i1 * SNOVA_lr + j1] = get_gf(sig, idx * SNOVA_lr + i1 * SNOVA_r + j1);
		}

	for (int ab = 1; ab < SNOVA_l; ab++)
		for (int i1 = 0; i1 < SNOVA_l; i1++)
			for (int j1 = 0; j1 < SNOVA_r; j1++) {
				uint16_t sum = 0;
				for (int k1 = 0; k1 < SNOVA_l; k1++) {
					sum ^= gf_Sx[ab * SNOVA_l2 + i1 * SNOVA_l + k1] * whipped[k1 * SNOVA_lr + j1];
				}
				whipped[i1 * SNOVA_lr + ab * SNOVA_r + j1] = gf16_compress(sum);
			}
}

/**
 * sum_t0 += P * whipped
 */
static SNOVA_NOINLINE void mul_right(uint16_t *sum_t0, const uint16_t *P, const uint8_t *whipped) {
	for (int i1 = 0; i1 < SNOVA_l; i1++)
		for (int k1 = 0; k1 < SNOVA_l; k1++)
			for (int b1 = 0; b1 < SNOVA_lr; ++b1) {
				sum_t0[i1 * SNOVA_lr + b1] ^= P[i1 * SNOVA_l + k1] * whipped[k1 * SNOVA_lr + b1];
			}
}

/**
 * whipped_F += whipped^t * sum_t0
 */
static SNOVA_NOINLINE void mul_left(uint8_t *whipped_F, const uint8_t *whipped, const uint16_t *sum_t0) {
	for (int a1 = 0; a1 < SNOVA_lr; ++a1)
		for (int b1 = 0; b1 < SNOVA_lr; ++b1) {
			uint16_t sum = 0;
			for (int k1 = 0; k1 < SNOVA_l; k1++) {
				sum ^= whipped[k1 * SNOVA_lr + a1] * sum_t0[k1 * SNOVA_lr + b1];
			}
			add_gf(whipped_F, a1 * SNOVA_lr + b1, gf16_compress(sum));
		}
}

/**
 * Apply A, B, q1 and q2, aka E matrix. Adds the contribution of mi_prime to the packed hash.
 */
static SNOVA_NOINLINE void apply_E(uint8_t *hash, const uint8_t *whipped_F, int mi_prime) {
	uint8_t gfm_temp1[SNOVA_r2];
	uint8_t gfm_temp2[SNOVA_lr];
	uint16_t sum;

	for (int alpha = 0; alpha < SNOVA_alpha; ++alpha) {
		int mi = (mi_prime + SNOVA_m1 * SNOVA_alpha - alpha) % SNOVA_m1;
		int mi_alpha = mi * SNOVA_alpha + alpha;

		if (mi >= SNOVA_o) {
			continue;
		}

		// apply q1 and q2
		for (int i1 = 0; i1 < SNOVA_r; i1++)
			for (int j1 = 0; j1 < SNOVA_r; j1++) {
				uint16_t sum1 = 0;
				for (int a1 = 0; a1 < SNOVA_l; ++a1) {
					sum = 0;
					for (int b1 = 0; b1 < SNOVA_l; ++b1) {
						sum ^= get_gf(whipped_F, (a1 * SNOVA_r + i1) * SNOVA_lr + b1 * SNOVA_r + j1) * gf16_expand(fixedq2[mi_alpha * SNOVA_l + b1]);
					}
					sum1 ^= gf16_compress(sum) * gf16_expand(fixedq1[mi_alpha * SNOVA_l + a1]);
				}
				gfm_temp1[i1 * SNOVA_r + j1] = gf16_compress(sum1);
			}

		// A and B
		for (int i1 = 0; i1 < SNOVA_r; i1++)
			for (int j1 = 0; j1 < SNOVA_l; j1++) {
				sum = 0;
				for (int k1 = 0; k1 < SNOVA_r; k1++) {
					sum ^= gfm_temp1[i1 * SNOVA_r + k1] * gf16_expand(fixedBm[mi_alpha * SNOVA_lr + k1 * SNOVA_l + j1]);
				}
				gfm_temp2[i1 * SNOVA_l + j1] = gf16_compress(sum);
			}

		for (int i1 = 0; i1 < SNOVA_r; i1++)
			for (int j1 = 0; j1 < SNOVA_l; j1++) {
				sum = 0;
				for (int k1 = 0; k1 < SNOVA_r; k1++) {
					sum ^= gf16_expand(fixedAm[mi_alpha * SNOVA_r2 + i1 * SNOVA_r + k1]) * gfm_temp2[k1 * SNOVA_l + j1];
				}
				add_gf(hash, mi * SNOVA_lr + i1 * SNOVA_l + j1, gf16_compress(sum));
			}
	}
}

/**
 * Sign
 */

// Number of equations and variables of the linear system
#define SNOVA_olr (SNOVA_o * SNOVA_lr)

// Packed row of the augmented matrix, the last column is the constant term
#define BYTES_ROW (SNOVA_olr / 2 + 1)

// Upper triangular augmented matrix. Row i starts at the byte that contains column i.
#define TRI_OFFSET(i) ((i) * BYTES_ROW - (((i) - 1) * ((i) - 1)) / 4)
#define BYTES_TRI TRI_OFFSET(SNOVA_olr)

// Whipped F12 and F21 for all mi_prime
#define BYTES_WHIPPED_FO ((SNOVA_m1 * SNOVA_l * SNOVA_o * SNOVA_lr + 1) / 2)
#define whipped_FO_idx(mi_prime, ab, no) ((((mi_prime) * SNOVA_l + (ab)) * SNOVA_o + (no)) * SNOVA_lr)

/**
 * whipped_F12 += M^t * whipped, for a single block
 */
static SNOVA_NOINLINE void add_whipped_F12(uint8_t *whipped_F12, int mi_prime, int no, const uint16_t *M, const uint8_t *whipped) {
	for (int i1 = 0; i1 < SNOVA_l; i1++)
		for (int b1 = 0; b1 < SNOVA_lr; ++b1) {
			uint16_t sum = 0;
			for (int k1 = 0; k1 < SNOVA_l; k1++) {
				sum ^= M[k1 * SNOVA_l + i1] * whipped[k1 * SNOVA_lr + b1];
			}
			add_gf(whipped_F12, whipped_FO_idx(mi_prime, i1, no) + b1, gf16_compress(sum));
		}
}

/**
 * Calculate the vinegar dependent data: The constant terms of the equations are added to rhs.
 * The data needed to create the matrix is written to whipped_F12 and whipped_F21.
 */
static SNOVA_NOINLINE void sign_calc_F(uint8_t *rhs, uint8_t *whipped_F12, uint8_t *whipped_F21, const uint8_t *sig,
                                       const uint8_t *T12, const uint8_t *pk_seed) {
	uint8_t whipped_F11[BYTES_WHIPPED_F];
	uint16_t sum_t0[SNOVA_l * SNOVA_lr];
	uint16_t F12[SNOVA_o * SNOVA_l2];
	uint8_t whipped[SNOVA_l * SNOVA_lr];
	uint16_t P[SNOVA_l2];
	uint8_t T[SNOVA_l2];
	uint16_t sum;
	pkx_t pkx;

	memset(whipped_F12, 0, BYTES_WHIPPED_FO);
	memset(whipped_F21, 0, BYTES_WHIPPED_FO);
	pkx_init(&pkx, pk_seed);

	for (int mi_prime = 0; mi_prime < SNOVA_m1; ++mi_prime) {
		memset(whipped_F11, 0, sizeof(whipped_F11));

		// P11
		pkx_goto_P11(&pkx, mi_prime);
		for (int ni = 0; ni < SNOVA_v; ++ni) {
			memset(sum_t0, 0, sizeof(sum_t0));
			memset(F12, 0, sizeof(F12));

			for (int nj = 0; nj < SNOVA_v; ++nj) {
				pkx_get_matrix(P, &pkx);
				whip_sig(whipped, sig, nj);
				mul_right(sum_t0, P, whipped);
				add_P_T12(F12, T, P, T12, nj);
			}

			for (int i1 = 0; i1 < SNOVA_l * SNOVA_lr; ++i1) {
				sum_t0[i1] = gf16_reduce(sum_t0[i1]);
			}
			for (int i1 = 0; i1 < SNOVA_o * SNOVA_l2; i1++) {
				F12[i1] = gf16_reduce(F12[i1]);
			}

			whip_sig(whipped, sig, ni);
			mul_left(whipped_F11, whipped, sum_t0);

			for (int no = 0; no < SNOVA_o; no++) {
				// (P11 * T12)^t * whipped
				add_whipped_F12(whipped_F12, mi_prime, no, &F12[no * SNOVA_l2], whipped);

				// T12^t * P11 * whipped
				get_T12(T, T12, ni, no);
				for (int b1 = 0; b1 < SNOVA_l; ++b1)
					for (int i1 = 0; i1 < SNOVA_l; i1++)
						for (int j1 = 0; j1 < SNOVA_r; j1++) {
							sum = 0;
							for (int k1 = 0; k1 < SNOVA_l; k1++) {
								sum ^= T[i1 * SNOVA_l + k1] * sum_t0[k1 * SNOVA_lr + b1 * SNOVA_r + j1];
							}
							add_gf(whipped_F21, whipped_FO_idx(mi_prime, b1, no) + i1 * SNOVA_r + j1, gf16_compress(sum));
						}
			}
		}

		apply_E(rhs, whipped_F11, mi_prime);

		// P12
		pkx_goto_P12(&pkx, mi_prime);
		for (int nj = 0; nj < SNOVA_v; ++nj) {
			whip_sig(whipped, sig, nj);
			for (int no = 0; no < SNOVA_o; no++) {
				pkx_get_matrix(P, &pkx);
				add_whipped_F12(whipped_F12, mi_prime, no, P, whipped);
			}
		}

		// P21
		pkx_goto_P21(&pkx, mi_prime);
		for (int no = 0; no < SNOVA_o; no++) {
			memset(sum_t0, 0, sizeof(sum_t0));
			for (int nj = 0; nj < SNOVA_v; ++nj) {
				pkx_get_matrix(P, &pkx);
				whip_sig(whipped, sig, nj);
				mul_right(sum_t0, P, whipped);
			}
			for (int b1 = 0; b1 < SNOVA_l; ++b1)
				for (int i1 = 0; i1 < SNOVA_l; i1++)
					for (int j1 = 0; j1 < SNOVA_r; j1++) {
						add_gf(whipped_F21, whipped_FO_idx(mi_prime, b1, no) + i1 * SNOVA_r + j1,
						       gf16_compress(sum_t0[i1 * SNOVA_lr + b1 * SNOVA_r + j1]));
					}
		}
	}
}

/**
 * Wrapper of sign_calc_F, such that T12 does not use stack space while solving the linear system.
 */
static SNOVA_NOINLINE void sign_prepare(uint8_t *rhs, uint8_t *whipped_F12, uint8_t *whipped_F21, const uint8_t *sig,
                                        const uint8_t *sk) {
	uint8_t T12[BYTES_T12];

	expand_T12(T12, sk + SEED_LENGTH_PUBLIC);
	sign_calc_F(rhs, whipped_F12, whipped_F21, sig, T12, sk);
}

/**
 * Create row (mi, ti1, ti2) of the linear system, without the constant term
 */
static SNOVA_NOINLINE void sign_create_row(uint8_t *row, const uint8_t *whipped_F12, const uint8_t *whipped_F21, int mi,
        int ti1, int ti2) {
	// Combined coefficients of A and q1, and B and q2. These are public
	uint16_t Aq1[SNOVA_lr];
	uint16_t Bq2[SNOVA_lr];
	uint16_t Q1[SNOVA_l2];
	uint16_t Q2[SNOVA_l2];
	uint8_t temp12[SNOVA_l];
	uint8_t temp21[SNOVA_l];

	memset(row, 0, BYTES_ROW);

	for (int alpha = 0; alpha < SNOVA_alpha; ++alpha) {
		int mi_prime = i_prime(mi, alpha);
		int mi_alpha = mi * SNOVA_alpha + alpha;
		const uint8_t *A = &fixedAm[mi_alpha * SNOVA_r2 + ti1 * SNOVA_r];
		const uint8_t *B = &fixedBm[mi_alpha * SNOVA_lr];
		const uint8_t *q1 = &fixedq1[mi_alpha * SNOVA_l];
		const uint8_t *q2 = &fixedq2[mi_alpha * SNOVA_l];

		for (int b1 = 0; b1 < SNOVA_l; ++b1)
			for (int k1 = 0; k1 < SNOVA_r; k1++) {
				Aq1[b1 * SNOVA_r + k1] = gf16_reduce(gf16_expand(A[k1]) * q1[b1]);
				Bq2[b1 * SNOVA_r + k1] = gf16_reduce(gf16_expand(B[k1 * SNOVA_l + ti2]) * q2[b1]);
			}

		for (int i1 = 0; i1 < SNOVA_l2; i1++) {
			uint16_t sum1 = 0;
			uint16_t sum2 = 0;
			for (int j1 = 0; j1 < SNOVA_l; j1++) {
				sum1 ^= gf16_expand(q1[j1]) * gf_S[j1 * SNOVA_l2 + i1];
				sum2 ^= gf16_expand(q2[j1]) * gf_S[j1 * SNOVA_l2 + i1];
			}
			Q1[i1] = gf16_reduce(sum1);
			Q2[i1] = gf16_reduce(sum2);
		}

		for (int no = 0; no < SNOVA_o; no++) {
			for (int i1 = 0; i1 < SNOVA_l; i1++) {
				uint16_t sum12 = 0;
				uint16_t sum21 = 0;
				for (int b1 = 0; b1 < SNOVA_l; ++b1)
					for (int k1 = 0; k1 < SNOVA_r; k1++) {
						sum12 ^= get_gf(whipped_F12, whipped_FO_idx(mi_prime, i1, no) + b1 * SNOVA_r + k1) * Aq1[b1 * SNOVA_r + k1];
						sum21 ^= get_gf(whipped_F21, whipped_FO_idx(mi_prime, b1, no) + i1 * SNOVA_r + k1) * Bq2[b1 * SNOVA_r + k1];
					}
				temp12[i1] = gf16_compress(sum12);
				temp21[i1] = gf16_compress(sum21);
			}

			for (int tj1 = 0; tj1 < SNOVA_l; tj1++) {
				uint16_t sum12 = 0;
				uint16_t sum21 = 0;
				for (int k1 = 0; k1 < SNOVA_l; k1++) {
					sum12 ^= temp12[k1] * Q2[k1 * SNOVA_l + tj1];
					sum21 ^= temp21[k1] * Q1[tj1 * SNOVA_l + k1];
				}
				sum12 = gf16_compress(sum12);
				sum21 = gf16_compress(sum21);

				for (int tj2 = 0; tj2 < SNOVA_r; tj2++) {
					uint16_t val = (sum12 * gf16_expand(B[tj2 * SNOVA_l + ti2])) ^ (sum21 * gf16_expand(A[tj2]));
					add_gf(row, no * SNOVA_lr + tj1 * SNOVA_r + tj2, gf16_compress(val));
				}
			}
		}
	}
}

/**
 * Packed row operation dst += val * src. Multiplies two elements at a time.
 */
static inline void row_muladd(uint8_t *dst, const uint8_t *src, uint32_t val, int num_bytes) {
	uint32_t valx = gf16_expand(val);

	for (int i = 0; i < num_bytes; i++) {
		uint32_t a = ((src[i] & 0xf) | ((uint32_t)(src[i] >> 4) << 16)) * valx;
		// gf16_compress of both halves
		a = (a & 0xf000f) ^ ((a >> 3) & 0xe000e) ^ ((a >> 6) & 0xe000e) ^ ((a >> 7) & 0x10001) ^ ((a >> 9) & 0xe000e) ^
		    ((a >> 10) & 0x30003) ^ ((a >> 12) & 0xe000e) ^ ((a >> 13) & 0x70007);
		dst[i] ^= (uint8_t)(a | (a >> 12));
	}
}

/**
 * Constant time GF(16) inverse, maps 0 to 0.
 *
 * Use that x^q = x and therefore x^(q-2) = x^-1
 */
static inline uint16_t ct_gf_inverse(uint16_t val) {
	uint16_t fact = val;
	uint16_t res = 1;

	for (int i = 0; i < 3; i++) {
		fact = fact * gf16_expand(fact);
		fact = gf16_compress(fact);
		res = res * gf16_expand(fact);
		res = gf16_compress(res);
	}
	return res;
}

/**
 * Gaussian elimination in constant time, adds a single row to the triangular matrix.
 *
 * Row i of the matrix is either zero, or has a leading one in column i. The operations on the new row for column i are
 *
 *  - If row i of the matrix is zero, and the new row has a nonzero element in column i, then the normalized new row is stored
 *    as row i of the matrix. The subsequent elimination step then reduces the new row to zero.
 *  - Otherwise, the matrix does not change and element i of the new row is eliminated.
 *
 * The linear system has a unique solution if and only if all diagonal elements are one after adding all of the rows.
 */
static SNOVA_NOINLINE void sign_add_row(uint8_t *tri, uint8_t *row) {
	for (int i = 0; i < SNOVA_olr; ++i) {
		uint8_t *tri_i = tri + TRI_OFFSET(i);
		uint8_t *row_i = row + i / 2;
		int num_bytes = BYTES_ROW - i / 2;
		uint16_t val = get_gf(row_i, i & 1);

		// The diagonal is either 0 or 1
		row_muladd(tri_i, row_i, ct_gf_inverse(val) * (1 ^ get_gf(tri_i, i & 1)), num_bytes);
		row_muladd(row_i, tri_i, val, num_bytes);
	}
}

/**
 * Create and solve the linear system. Adds the solution to the oil part of the signature, which must be zero on input.
 *
 * Returns nonzero if there is no unique solution.
 */
static SNOVA_NOINLINE int sign_solve(uint8_t *sig, const uint8_t *rhs, const uint8_t *whipped_F12, const uint8_t *whipped_F21) {
	uint8_t tri[BYTES_TRI];
	uint8_t row[BYTES_ROW];
	int flag_redo = 0;

	memset(tri, 0, sizeof(tri));

	for (int mi = 0; mi < SNOVA_o; ++mi)
		for (int ti1 = 0; ti1 < SNOVA_r; ti1++)
			for (int ti2 = 0; ti2 < SNOVA_l; ti2++) {
				sign_create_row(row, whipped_F12, whipped_F21, mi, ti1, ti2);
				add_gf(row, SNOVA_olr, get_gf(rhs, mi * SNOVA_lr + ti1 * SNOVA_l + ti2));
				sign_add_row(tri, row);
			}

	for (int i = 0; i < SNOVA_olr; ++i) {
		flag_redo |= 1 ^ get_gf(tri + TRI_OFFSET(i), i & 1);
	}

	// Back substitution. The result is not used if flag_redo is set.
	for (int i = SNOVA_olr - 1; i >= 0; --i) {
		const uint8_t *tri_i = tri + TRI_OFFSET(i);
		int first = i & ~1;
		uint16_t sum = get_gf(tri_i, SNOVA_olr - first);

		for (int k = i + 1; k < SNOVA_olr; ++k) {
			uint16_t val = get_gf(sig, SNOVA_v * SNOVA_lr + k);
			sum ^= get_gf(tri_i, k - first) * gf16_expand(val);
		}
		add_gf(sig, SNOVA_v * SNOVA_lr + i, gf16_compress(sum));
	}

	return flag_redo;
}

/**
 * Generate the vinegar values and set the oil values to zero
 */
static SNOVA_NOINLINE void sign_vinegar(uint8_t *sig, const uint8_t *sk_seed, const uint8_t *digest, size_t len_digest,
                                        const uint8_t *salt, uint8_t num_sign) {
	shake256_t instance = {0};

	memset(sig, 0, BYTES_GF(NUMGF_SIGNATURE));
	shake256_absorb(&instance, sk_seed, SEED_LENGTH_PRIVATE);
	shake256_absorb(&instance, digest, len_digest);
	shake256_absorb(&instance, salt, BYTES_SALT);
	shake256_absorb(&instance, &num_sign, 1);
	shake256_final(sig, NUM_GEN_SEC_BYTES, &instance);
#if (SNOVA_v * SNOVA_lr) & 1
	sig[NUM_GEN_SEC_BYTES - 1] &= 0xf;
#endif
}

/**
 * Create the linear system for the current vinegar values and solve it
 */
static SNOVA_NOINLINE int sign_attempt(uint8_t *sig, const uint8_t *sk, const uint8_t *digest, size_t len_digest,
                                       const uint8_t *salt) {
	uint8_t whipped_F12[BYTES_WHIPPED_FO];
	uint8_t whipped_F21[BYTES_WHIPPED_FO];
	uint8_t rhs[BYTES_HASH];
	int flag_redo;

	hash_combined(rhs, digest, len_digest, sk + SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE, salt);

	sign_prepare(rhs, whipped_F12, whipped_F21, sig, sk);
	flag_redo = sign_solve(sig, rhs, whipped_F12, whipped_F21);

	return flag_redo;
}

/**
 * Establish the signature using T12
 */
static SNOVA_NOINLINE void sign_apply_T12(uint8_t *sig, const uint8_t *sk_seed) {
	uint8_t T12[BYTES_T12];
	uint8_t T[SNOVA_l2];
	uint16_t sum;

	expand_T12(T12, sk_seed);

	for (int nv = 0; nv < SNOVA_v; ++nv)
		for (int no = 0; no < SNOVA_o; ++no) {
			get_T12(T, T12, nv, no);
			for (int i1 = 0; i1 < SNOVA_l; i1++)
				for (int j1 = 0; j1 < SNOVA_r; j1++) {
					sum = 0;
					for (int k1 = 0; k1 < SNOVA_l; k1++) {
						uint16_t val = get_gf(sig, (SNOVA_v + no) * SNOVA_lr + k1 * SNOVA_r + j1);
						sum ^= T[i1 * SNOVA_l + k1] * gf16_expand(val);
					}
					add_gf(sig, nv * SNOVA_lr + i1 * SNOVA_r + j1, gf16_compress(sum));
				}
		}
}

/**
 * Aggressively reduced memory version of Sign. Deterministic using the salt provided
 */
int SNOVA_NAMESPACE(sign)(const expanded_SK *skx_arg, uint8_t *sig, const uint8_t *digest, const size_t len_digest,
                          const uint8_t *salt) {
	const uint8_t *sk = (const uint8_t *)skx_arg;
	const uint8_t *sk_seed = sk + SEED_LENGTH_PUBLIC;
	uint8_t num_sign = 0;

	do {
		num_sign++;
		if (num_sign == 255) {
			// Probability of getting here is about q^{-254}
			memset(sig, 0, BYTES_SIGNATURE);
			return -1;
		}
		sign_vinegar(sig, sk_seed, digest, len_digest, salt, num_sign);
	} while (sign_attempt(sig, sk, digest, len_digest, salt));

	sign_apply_T12(sig, sk_seed);
	memcpy(sig + BYTES_SIGNATURE - BYTES_SALT, salt, BYTES_SALT);

	return 0;
}

/**
 * Verify
 */

/**
 * Add the contribution of a single quadrant of the public matrix to whipped_F.
 * The matrix is read from packed P22, starting at idx_p22, or from the expander if P22 is NULL.
 */
static SNOVA_NOINLINE void verify_quadrant(uint8_t *whipped_F, const uint8_t *sig, pkx_t *pkx, const uint8_t *P22, size_t idx_p22,
        int row_start, int row_end, int col_start, int col_end) {
	uint16_t sum_t0[SNOVA_l * SNOVA_lr];
	uint8_t whipped[SNOVA_l * SNOVA_lr];
	uint16_t P[SNOVA_l2];

	for (int ni = row_start; ni < row_end; ++ni) {
		memset(sum_t0, 0, sizeof(sum_t0));

		// Right
		for (int nj = col_start; nj < col_end; ++nj) {
			if (P22) {
				for (int i1 = 0; i1 < SNOVA_l2; i1++) {
					uint16_t val = get_gf(P22, idx_p22++);
					P[i1] = gf16_expand(val);
				}
			} else {
				pkx_get_matrix(P, pkx);
			}
			whip_sig(whipped, sig, nj);
			mul_right(sum_t0, P, whipped);
		}

		for (int i1 = 0; i1 < SNOVA_l * SNOVA_lr; ++i1) {
			sum_t0[i1] = gf16_reduce(sum_t0[i1]);
		}

		// Left
		whip_sig(whipped, sig, ni);
		mul_left(whipped_F, whipped, sum_t0);
	}
}

/**
 * Evaluate the public map and add the result to hash
 */
static SNOVA_NOINLINE void verify_eval(uint8_t *hash, const uint8_t *pk, const uint8_t *sig) {
	uint8_t whipped_F[BYTES_WHIPPED_F];
	pkx_t pkx;

	pkx_init(&pkx, pk);

	for (int mi_prime = 0; mi_prime < SNOVA_m1; ++mi_prime) {
		memset(whipped_F, 0, sizeof(whipped_F));

		pkx_goto_P11(&pkx, mi_prime);
		verify_quadrant(whipped_F, sig, &pkx, NULL, 0, 0, SNOVA_v, 0, SNOVA_v);
		pkx_goto_P12(&pkx, mi_prime);
		verify_quadrant(whipped_F, sig, &pkx, NULL, 0, 0, SNOVA_v, SNOVA_v, SNOVA_n);
		pkx_goto_P21(&pkx, mi_prime);
		verify_quadrant(whipped_F, sig, &pkx, NULL, 0, SNOVA_v, SNOVA_n, 0, SNOVA_v);
		verify_quadrant(whipped_F, sig, NULL, pk + SEED_LENGTH_PUBLIC, (size_t)mi_prime * SNOVA_o * SNOVA_o * SNOVA_l2,
		                SNOVA_v, SNOVA_n, SNOVA_v, SNOVA_n);

		apply_E(hash, whipped_F, mi_prime);
	}
}

/**
 * Aggressively reduced memory version of verify.
 */
int SNOVA_NAMESPACE(verify)(const expanded_PK *pkx, const uint8_t *sig, const uint8_t *digest, const size_t len_digest) {
	const uint8_t *pk = (const uint8_t *)pkx;
	const uint8_t *salt = sig + BYTES_SIGNATURE - BYTES_SALT;
	uint8_t hash[BYTES_HASH];

	// Start with the expected value. Adding the evaluated public map gives zero if and only if the signature is valid.
	uint8_t pk_hash[BYTES_PK_HASH];
	shake256(pk_hash, BYTES_PK_HASH, pk, BYTES_PK);
	hash_combined(hash, digest, len_digest, pk_hash, salt);

	verify_eval(hash, pk, sig);

	for (int i = 0; i < GF16_HASH; ++i) {
		if (get_gf(hash, i)) {
			return -1;
		}
	}

	return 0;
}
