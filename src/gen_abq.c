// SPDX-License-Identifier: MIT

/**
 * Tool to create the precomputed tables of snova_opt.c, snova_avx2.c and snova_gfni.c, the files abq/abq_opt_*.h, abq/abq_avx2_*.h
 * and abq/abq_gfni_*.h. The tables depend on the fixed A, B, q1 and q2 of abq_snova.h, and on S. The tables of snova_avx2.c are
 * also used by snova_neon.c.
 *
 * Select the implementation with SNOVA_OPT and the instance with the parameters, e.g.
 *
 *     gcc -I./abq -march=native -DSNOVA_OPT=21 -DSNOVA_NAME=SNOVA_I_B -DSNOVA_v=27 -DSNOVA_o=4 -DSNOVA_q=16 -DSNOVA_l=4 \
 *         -DSNOVA_r=6 -DSNOVA_m1=5 -o gen_abq gen_abq.c symmetric_avx2.c aes.c && ./gen_abq > abq/abq_gfni_i_b.h
 *
 * The GFNI tables are calculated using GFNI instructions. See also gen_abq.sh.
 *
 * Copyright (c) 2026 SNOVA TEAM
 */

#define SNOVA_GEN_TABLES

#if SNOVA_OPT == 10
#include "snova_opt.c"
#define IMPL_NAME "opt"
#elif SNOVA_OPT == 20
#include "snova_avx2.c"
#define IMPL_NAME "avx2"
#elif SNOVA_OPT == 21
#include "snova_gfni.c"
#define IMPL_NAME "gfni"
#else
#error "Unsupported SNOVA_OPT"
#endif

#include <stdlib.h>

#include "abq_snova.h"
#include "api.h"

/**
 * Multiplication table of GF(16)
 */
static uint8_t gf_multtab[SNOVA_q * SNOVA_q];

static void gen_multtab(void) {
	for (int a1 = 0; a1 < SNOVA_q; a1++)
		for (int b1 = 0; b1 < SNOVA_q; b1++) {
			gf_multtab[a1 * SNOVA_q + b1] = gf16_compress(a1 * gf16_expand(b1));
		}
}

#if SNOVA_OPT == 10

/**
 * The products q1[a] * q2[b]
 */
static void gen_tables(void) {
	for (int idx = 0; idx < SNOVA_o * SNOVA_alpha; idx++)
		for (int a1 = 0; a1 < SNOVA_l; a1++)
			for (int b1 = 0; b1 < SNOVA_l; b1++) {
				fixedq12[idx * SNOVA_l2 + a1 * SNOVA_l + b1] =
				    gf_multtab[fixedq1[idx * SNOVA_l + a1] * SNOVA_q + fixedq2[idx * SNOVA_l + b1]];
			}
}

#elif SNOVA_OPT == 20

/**
 * Convert the constants of abq_snova.h, to offsets in mult_tab
 */
static void abq_init(void) {
	abq_tab_t *tab = &fixed_abq_tab;
	abq_sign_tab_t *tabs = &fixed_abq_sign_tab;

	for (int mi_prime = 0; mi_prime < SNOVA_m1; mi_prime++) {
		int num = 0;
		for (int mi = 0; mi < SNOVA_o; mi++)
			for (int alpha = 0; alpha < SNOVA_alpha; alpha++) {
				if (i_prime(mi, alpha) != mi_prime) {
					continue;
				}
				const int idx = mi * SNOVA_alpha + alpha;
				const uint8_t *q1 = &fixedq1[idx * SNOVA_l];
				const uint8_t *q2 = &fixedq2[idx * SNOVA_l];
				uint16_t *qq = tab->qq[mi_prime][num / 2];
				const int shift = 4 * (num & 1);

				tab->lane[mi_prime][num] = idx;
				for (int a1 = 0; a1 < SNOVA_l; a1++) {
					const uint8_t *q1_tab = &gf_multtab[q1[a1] * SNOVA_q];
					for (int b1 = 0; b1 < SNOVA_l; b1++) {
						qq[a1 * SNOVA_l + b1] |= PUB_PAIR(q1_tab[q2[b1]] << shift, 0);
					}
				}
				num++;
			}
		if (num & 1) {
			tab->lane[mi_prime][num] = NUM_LANES;
		}
		tab->num_pairs[mi_prime] = (num + 1) / 2;
	}

	for (int idx = 0; idx < NUM_LANES; idx++) {
		const uint8_t *A = &fixedAm[idx * SNOVA_r2];
		const uint8_t *B = &fixedBm[idx * SNOVA_lr];

		for (int k1 = 0; k1 < SNOVA_r; k1++) {
			for (int i1 = 0; i1 < SNOVA_r; i1 += 2) {
				tab->A[idx][k1 * R_P + i1 / 2] =
				    PUB_PAIR(A[i1 * SNOVA_r + k1], i1 + 1 < SNOVA_r ? A[(i1 + 1) * SNOVA_r + k1] : 0);
			}
			for (int j1 = 0; j1 < SNOVA_l; j1 += 2) {
				tab->B[idx][k1 * L_P + j1 / 2] =
				    PUB_PAIR(B[k1 * SNOVA_l + j1], j1 + 1 < SNOVA_l ? B[k1 * SNOVA_l + j1 + 1] : 0);
			}
		}

		uint8_t Bt[SNOVA_lr + 1] = {0};
		for (int j1 = 0; j1 < SNOVA_l; j1++)
			for (int k1 = 0; k1 < SNOVA_r; k1++) {
				Bt[j1 * SNOVA_r + k1] = B[k1 * SNOVA_l + j1];
			}
		for (int i1 = 0; i1 < SNOVA_r2; i1 += 2) {
			tabs->A[idx][i1 / 2] = PUB_PAIR(A[i1], i1 + 1 < SNOVA_r2 ? A[i1 + 1] : 0);
		}
		for (int i1 = 0; i1 < SNOVA_lr; i1 += 2) {
			tabs->Bt[idx][i1 / 2] = PUB_PAIR(Bt[i1], Bt[i1 + 1]);
		}
	}
}

static void pshufb_init(void) {
	for (int ab = 0; ab < 256; ab++)
		for (int i1 = 0; i1 < 16; i1++) {
			mult_tab[16 * ab + i1] = gf_multtab[(ab & 0xf) * SNOVA_q + i1] | (gf_multtab[(ab >> 4) * SNOVA_q + i1] << 4);
		}

	for (int ab = 0; ab < SNOVA_l; ab++)
		for (int i1 = 0; i1 < SNOVA_l2; i1++) {
			S_cell[ab][i1] = gf16_compress(gf_Sx[ab * SNOVA_l2 + i1]);
		}

	for (int ab = 0; ab < SNOVA_l; ab++)
		for (int i1 = 0; i1 < SNOVA_l; i1++)
			for (int k1 = 0; k1 < SNOVA_l; k1++) {
				const uint8_t val = S_cell[ab][i1 * SNOVA_l + k1];
				const int row = ab * SNOVA_l + i1;
				S_pair[k1][row / 2] |= (row & 1) ? PUB_PAIR(0, val) : PUB_PAIR(val, 0);

				for (int odd = 0; odd < 2; odd++)
					for (int j1 = 0; j1 < 16; j1++) {
						S_whip[odd][ab / 2][k1][(i1 + odd) / 2][ab & 1][j1] |= gf_multtab[val * SNOVA_q + j1]
						    << (4 * ((i1 + odd) & 1));
					}
			}
}

#elif SNOVA_OPT == 21

/**
 * Rearrange the constants of abq_snova.h
 */
static void abq_init(void) {
	gfni_abq_t *tab = &fixed_abq_tab;
	gfni_abq_sign_t *tabs = &fixed_abq_sign_tab;

	// Grouped by mi_prime, such that the stores stay within the same part of the tables
	for (int mi_prime = 0; mi_prime < SNOVA_m1; mi_prime++)
		for (int mi = 0; mi < SNOVA_o; mi++)
			for (int alpha = 0; alpha < SNOVA_alpha; alpha++) {
				if (i_prime(mi, alpha) != mi_prime) {
					continue;
				}
				const int slot = alpha / SNOVA_m1;
				const int lane = mi * LANES + slot;
				const int idx = mi * SNOVA_alpha + alpha;

				const uint8_t *A = &fixedAm[idx * SNOVA_r2];
				const uint8_t *B = &fixedBm[idx * SNOVA_lr];
				const uint8_t *q1 = &fixedq1[idx * SNOVA_l];
				const uint8_t *q2 = &fixedq2[idx * SNOVA_l];
				uint8_t Q1[SNOVA_l2];
				uint8_t Q2[SNOVA_l2];

				// Q = sum_j q[j] * S^j
				for (int i1 = 0; i1 < SNOVA_l2; i1++) {
					uint16_t sum1 = 0;
					uint16_t sum2 = 0;
					for (int j1 = 0; j1 < SNOVA_l; j1++) {
						sum1 ^= q1[j1] * gf_Sx[j1 * SNOVA_l2 + i1];
						sum2 ^= q2[j1] * gf_Sx[j1 * SNOVA_l2 + i1];
					}
					Q1[i1] = gf16_compress(sum1);
					Q2[i1] = gf16_compress(sum2);
				}

				// q2 (x) B and q1 (x) A^t. Both rows of a row pair belong to this lane, so every byte is stored once
				for (int pair = 0; pair < LR_P; pair++) {
					// If lr is odd, the last odd row is padding: it uses the row of gf_multtab for zero
					const int has_odd = 2 * pair + 1 < SNOVA_lr;
					const int row0 = 2 * pair;
					const int row1 = has_odd ? 2 * pair + 1 : row0;
					const uint8_t *q2_0 = &gf_multtab[q2[row0 / SNOVA_r] * SNOVA_q];
					const uint8_t *q2_1 = &gf_multtab[has_odd ? q2[row1 / SNOVA_r] * SNOVA_q : 0];
					const uint8_t *q1_0 = &gf_multtab[q1[row0 / SNOVA_r] * SNOVA_q];
					const uint8_t *q1_1 = &gf_multtab[has_odd ? q1[row1 / SNOVA_r] * SNOVA_q : 0];
					const uint8_t *B0 = &B[(row0 % SNOVA_r) * SNOVA_l];
					const uint8_t *B1 = &B[(row1 % SNOVA_r) * SNOVA_l];
					const uint8_t *A0 = &A[row0 % SNOVA_r];
					const uint8_t *A1 = &A[row1 % SNOVA_r];

					for (int j1 = 0; j1 < SNOVA_l; j1++) {
						tab->q2B[mi_prime][pair * LLN_S + j1 * OLANES + lane] = q2_0[B0[j1]] | (q2_1[B1[j1]] << 4);
					}
					for (int i1 = 0; i1 < SNOVA_r; i1++) {
						tabs->q1A[mi_prime][pair * RLN_S + i1 * OLANES + lane] = q1_0[A0[i1 * SNOVA_r]] | (q1_1[A1[i1 * SNOVA_r]] << 4);
					}
				}
				for (int a1 = 0; a1 < SNOVA_l; a1++) {
					tab->q1[mi_prime][a1][lane] = q1[a1];
				}
				for (int i1 = 0; i1 < SNOVA_r2; i1++) {
					tab->A[mi_prime][i1][lane] = A[i1];
				}

				for (int i1 = 0; i1 < SNOVA_l; i1++)
					for (int k1 = 0; k1 < SNOVA_l; k1++) {
						for (int j1 = 0; j1 < SNOVA_l; j1++) {
							tabs->Q1[mi_prime][(i1 * SNOVA_l + k1) * LLN_S + j1 * OLANES + lane] = Q1[i1 * SNOVA_l + k1];
						}
						for (int j1 = 0; j1 < SNOVA_r; j1++) {
							tabs->Q2[mi_prime][(i1 * SNOVA_l + k1) * RLN_S + j1 * OLANES + lane] = Q2[k1 * SNOVA_l + i1];
						}
					}
			}
}

/**
 * Quads of the matrices [row][lane] with the elements of A and B for every mi. The lanes of mi_prime are at mi_prime * LANES,
 * in the same order as in abq_init.
 */
static void abq_quads_init(void) {
	gfni_abq_sign_t *tabs = &fixed_abq_sign_tab;

	for (int mi = 0; mi < SNOVA_o; mi++) {
		alignas(32) uint8_t At[R2_P][2 * KQ] = {{0}};
		alignas(32) uint8_t Bt[LR_P][2 * KQ] = {{0}};

		for (int alpha = 0; alpha < SNOVA_alpha; alpha++) {
			const int idx = mi * SNOVA_alpha + alpha;
			const int lane = i_prime(mi, alpha) * LANES + alpha / SNOVA_m1;
			const uint8_t *A = &fixedAm[idx * SNOVA_r2];
			const uint8_t *B = &fixedBm[idx * SNOVA_lr];

			for (int ti1 = 0; ti1 < SNOVA_r; ti1++)
				for (int tj2 = 0; tj2 < SNOVA_r; tj2++) {
					const int row = ti1 * SNOVA_r + tj2;
					At[row / 2][lane] |= A[ti1 * SNOVA_r + tj2] << (4 * (row & 1));
				}
			for (int ti2 = 0; ti2 < SNOVA_l; ti2++)
				for (int tj2 = 0; tj2 < SNOVA_r; tj2++) {
					const int row = ti2 * SNOVA_r + tj2;
					Bt[row / 2][lane] |= B[tj2 * SNOVA_l + ti2] << (4 * (row & 1));
				}
		}
		for (int p1 = 0; p1 < R2_P; p1++) {
			quads_row(tabs->AQ[mi][p1], At[p1], 2 * KQ);
		}
		for (int p1 = 0; p1 < LR_P; p1++) {
			quads_row(tabs->BQ[mi][p1], Bt[p1], 2 * KQ);
		}
	}
}

static void gfni_init(void) {
	for (int ab = 0; ab < SNOVA_l; ab++)
		for (int i1 = 0; i1 < SNOVA_l2; i1++) {
			uint8_t val = gf16_compress(gf_Sx[ab * SNOVA_l2 + i1]);
			S_cell[ab][i1] = val;
			memset(&S_whip[i1][ab * SNOVA_r], val, SNOVA_r);
		}
	for (int i1 = 0; i1 < LR_S; i1++) {
		S_repeat[i1] = i1 % SNOVA_r;
	}
}

#endif

#if SNOVA_OPT != 10 && SNOVA_l == 5
/**
 * Tables to convert cells to row pairs, see pack_cells in snova_avx2.c and snova_gfni.c.
 */
static void pack_init(void) {
	for (int odd = 0; odd < 2; odd++)
		for (int start = 0; start < 2; start++)
			for (int cell = 0; cell < 3; cell++)
				for (int lane = 0; lane < 2; lane++) {
					pack_tab_t *tab = &pack_tab[odd][start][cell];
					const int offset = (start + cell + 3 * lane) & 1;

					memset(&tab->even[16 * lane], 0x80, 16);
					memset(&tab->odd[16 * lane], 0x80, 16);
					for (int p1 = 0; p1 < 3; p1++)
						for (int j1 = 0; j1 < 5; j1++) {
							const int idx = 16 * lane + 5 * ((p1 + cell) % 3) + j1;
							const int row = 2 * p1 - odd;
							const int pos = offset + row * 5 + j1;

							if (row >= 0) {
								tab->even[idx] = pos / 2;
							}
							if (row + 1 < 5) {
								tab->odd[idx] = (pos + 5) / 2;
							}
							tab->select[idx] = ((pos + 5) & 1) ? 0x0f : 0xf0;
							tab->swap[idx] = ((pos + 5) & 1) ? 0x00 : 0xff;
						}
				}
}
#endif

/**
 * Output of C initializers
 */

#define DIMS(...) (const size_t[]){__VA_ARGS__}, sizeof((const size_t[]){__VA_ARGS__}) / sizeof(size_t)

static void print_indent(int depth) {
	for (int i1 = 0; i1 < depth; i1++) {
		printf("\t");
	}
}

static uint64_t get_value(const uint8_t *data, size_t size, size_t idx) {
	switch (size) {
	case 1:
		return data[idx];
	case 2: {
		uint16_t val;
		memcpy(&val, data + 2 * idx, 2);
		return val;
	}
	default: {
		uint64_t val;
		memcpy(&val, data + 8 * idx, 8);
		return val;
	}
	}
}

// Print a fully bracketed initializer of an array of unsigned integers, with the given dimensions
static void print_array(const void *data, size_t size, const size_t *dims, size_t ndims, int depth) {
	const size_t per_line = size == 8 ? 4 : 16;
	size_t count = 1;
	for (size_t i1 = 1; i1 < ndims; i1++) {
		count *= dims[i1];
	}

	if (ndims > 1) {
		printf("{\n");
		for (size_t i1 = 0; i1 < dims[0]; i1++) {
			print_indent(depth + 1);
			print_array((const uint8_t *)data + i1 * count * size, size, dims + 1, ndims - 1, depth + 1);
			printf(",\n");
		}
		print_indent(depth);
		printf("}");
		return;
	}

	const int multiline = dims[0] > per_line;
	printf(multiline ? "{\n" : "{");
	for (size_t i1 = 0; i1 < dims[0]; i1++) {
		const uint64_t val = get_value(data, size, i1);
		if (multiline && i1 % per_line == 0) {
			print_indent(depth + 1);
		}
		if (size == 8) {
			printf("0x%016llxull", (unsigned long long)val);
		} else {
			printf("0x%02llx", (unsigned long long)val);
		}
		if (i1 + 1 < dims[0]) {
			printf((multiline && i1 % per_line == per_line - 1) ? ",\n" : ", ");
		}
	}
	if (multiline) {
		printf("\n");
		print_indent(depth);
	}
	printf("}");
}

// Print a table of total_size bytes. The dimensions must match the declaration exactly.
static void print_table(const void *data, size_t total_size, const size_t *dims, size_t ndims, int depth) {
	size_t count = 1;
	for (size_t i1 = 0; i1 < ndims; i1++) {
		count *= dims[i1];
	}
	const size_t size = total_size / count;
	if (size * count != total_size || (size != 1 && size != 2 && size != 8)) {
		fprintf(stderr, "Dimensions do not match the size of the table\n");
		exit(1);
	}
	print_array(data, size, dims, ndims, depth);
}

#define PRINT_TABLE(decl, var, ...)                                       \
	do {                                                                  \
		printf("\nstatic %s = ", decl);                                   \
		print_table(var, sizeof(var), DIMS(__VA_ARGS__), 0);              \
		printf(";\n");                                                    \
	} while (0)

#define PRINT_FIELD(var, ...)                                             \
	do {                                                                  \
		printf("\t");                                                     \
		print_table(var, sizeof(var), DIMS(__VA_ARGS__), 1);              \
		printf(",\n");                                                    \
	} while (0)

int main(void) {
	gen_multtab();

	char name[] = CRYPTO_ALGNAME;
	char *aes = strstr(name, "_AES");
	if (aes) {
		*aes = 0;
	}

	printf("// SPDX-License-Identifier: MIT\n\n");
	printf("/**\n * Precomputed tables of snova_%s.c for %s  (o=%d, l=%d, r=%d)\n", IMPL_NAME, name, SNOVA_o, SNOVA_l, SNOVA_r);
	printf(" *\n * Generated by gen_abq.c, do not edit.\n");
	printf(" *\n * Copyright (c) 2026 SNOVA TEAM\n */\n\n");
	printf("_Static_assert(SNOVA_o == %d && SNOVA_l == %d && SNOVA_r == %d && SNOVA_m1 == %d, \"Wrong parameters\");\n", SNOVA_o,
	       SNOVA_l, SNOVA_r, SNOVA_m1);

#if SNOVA_OPT == 10
	gen_tables();
	PRINT_TABLE("const uint8_t fixedq12[SNOVA_o * SNOVA_alpha * SNOVA_l2]", fixedq12, SNOVA_o * SNOVA_alpha * SNOVA_l2);

#elif SNOVA_OPT == 20
#if SNOVA_l == 5
	pack_init();
#endif
	pshufb_init();
	abq_init();

	PRINT_TABLE("alignas(64) const uint8_t mult_tab[256 * 16]", mult_tab, 256 * 16);

	printf("\nstatic alignas(64) const abq_tab_t fixed_abq_tab = {\n");
	PRINT_FIELD(fixed_abq_tab.num_pairs, SNOVA_m1);
	PRINT_FIELD(fixed_abq_tab.lane, SNOVA_m1, MI_LANES);
	PRINT_FIELD(fixed_abq_tab.qq, SNOVA_m1, MI_LANES / 2, SNOVA_l2);
	PRINT_FIELD(fixed_abq_tab.A, NUM_LANES + 1, SNOVA_r * R_P);
	PRINT_FIELD(fixed_abq_tab.B, NUM_LANES + 1, SNOVA_r * L_P);
	printf("};\n");

	printf("\nstatic alignas(64) const abq_sign_tab_t fixed_abq_sign_tab = {\n");
	PRINT_FIELD(fixed_abq_sign_tab.A, NUM_LANES, R2_P);
	PRINT_FIELD(fixed_abq_sign_tab.Bt, NUM_LANES, LR_P);
	printf("};\n");

	PRINT_TABLE("alignas(32) const uint8_t S_cell[SNOVA_l][32]", S_cell, SNOVA_l, 32);
	PRINT_TABLE("const uint16_t S_pair[SNOVA_l][L2_P]", S_pair, SNOVA_l, L2_P);
	PRINT_TABLE("alignas(32) const uint8_t S_whip[2][L_P][SNOVA_l][WHIP_P][2][16]", S_whip, 2, L_P, SNOVA_l, WHIP_P, 2, 16);

#elif SNOVA_OPT == 21
#if SNOVA_l == 5
	pack_init();
#endif
	gfni_init();
	abq_init();
	abq_quads_init();

	printf("\nstatic alignas(64) const gfni_abq_t fixed_abq_tab = {\n");
	PRINT_FIELD(fixed_abq_tab.q2B, SNOVA_m1, LR_P * LLN_S);
	PRINT_FIELD(fixed_abq_tab.q1, SNOVA_m1, SNOVA_l, OLANES_S);
	PRINT_FIELD(fixed_abq_tab.A, SNOVA_m1, SNOVA_r2, OLANES_S);
	printf("};\n");

	printf("\nstatic alignas(64) const gfni_abq_sign_t fixed_abq_sign_tab = {\n");
	PRINT_FIELD(fixed_abq_sign_tab.q1A, SNOVA_m1, LR_P * RLN_S);
	PRINT_FIELD(fixed_abq_sign_tab.Q1, SNOVA_m1, SNOVA_l2 * LLN_S);
	PRINT_FIELD(fixed_abq_sign_tab.Q2, SNOVA_m1, SNOVA_l2 * RLN_S);
	PRINT_FIELD(fixed_abq_sign_tab.AQ, SNOVA_o, R2_P, KQ);
	PRINT_FIELD(fixed_abq_sign_tab.BQ, SNOVA_o, LR_P, KQ);
	printf("};\n");

	PRINT_TABLE("alignas(32) const uint8_t S_cell[SNOVA_l][32]", S_cell, SNOVA_l, 32);
	PRINT_TABLE("alignas(32) const uint8_t S_whip[SNOVA_l2][LR_S]", S_whip, SNOVA_l2, LR_S);
	PRINT_TABLE("alignas(32) const uint8_t S_repeat[LR_S]", S_repeat, LR_S);
#endif

#if SNOVA_OPT != 10 && SNOVA_l == 5
	printf("\nstatic alignas(32) const pack_tab_t pack_tab[2][2][3] = {\n");
	for (int odd = 0; odd < 2; odd++) {
		printf("\t{\n");
		for (int start = 0; start < 2; start++) {
			printf("\t\t{\n");
			for (int cell = 0; cell < 3; cell++) {
				const pack_tab_t *tab = &pack_tab[odd][start][cell];
				printf("\t\t\t{\n\t\t\t\t");
				print_table(tab->even, sizeof(tab->even), DIMS(32), 4);
				printf(",\n\t\t\t\t");
				print_table(tab->odd, sizeof(tab->odd), DIMS(32), 4);
				printf(",\n\t\t\t\t");
				print_table(tab->select, sizeof(tab->select), DIMS(32), 4);
				printf(",\n\t\t\t\t");
				print_table(tab->swap, sizeof(tab->swap), DIMS(32), 4);
				printf(",\n\t\t\t},\n");
			}
			printf("\t\t},\n");
		}
		printf("\t},\n");
	}
	printf("};\n");
#endif

	return 0;
}
