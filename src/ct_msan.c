// SPDX-License-Identifier: MIT

/**
 * Constant time test using the clang MemorySanitizer (MSan), as an alternative to valgrind.
 *
 * Secrets are marked as uninitialized. MSan then reports every conditional branch and every memory address that depends on a
 * secret. Usage:
 *
 * make clean ct_msan OPT=AVX2
 *
 * or use ct_msan.sh to test all implementations. The exit code is zero only if there are no unexpected reports.
 *
 * The test replaces the MSan report functions, see the --wrap linker options in the Makefile. This makes it possible to accept
 * known reports, and to report every code location only once.
 */

#include <sanitizer/common_interface_defs.h>
#include <sanitizer/msan_interface.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "api.h"
#include "rng.h"
#include "symmetric.h"

#ifndef CT_TESTS
#define CT_TESTS 32
#endif

/**
 * Accepted reports. Signing starts over if the linear system has no unique solution. The number of attempts is
 * considered to be public, as in the Valgrind suppression file constant_time.
 *
 * Matches the text of the source line instead of the line number. The line must be in the sign function itself, or in the
 * sign_impl function that it wraps.
 */
static const struct {
	const char *file;
	const char *line;
} accepted[] = {
	{"snova_opt.c", "if (solve_gauss(solution, gauss)) {"},
	{"snova_avx2.c", "} while (flag_redo);"},
	{"snova_gfni.c", "} while (flag_redo);"},
	{"snova_neon.c", "} while (flag_redo);"},
	{"snova_memopt.c", "} while (sign_attempt(sig, sk, digest, len_digest, salt));"},
	{"snova_tinymem.c", "} while (sign_attempt(sig, sk, digest, len_digest, salt));"},
};

/**
 * Report handling. Not instrumented.
 */

// The compiler does not know that instrumented code can call the report functions, so use volatile
#define MAX_REPORTS 4096
#define MAX_PRINT 50

static void *volatile seen[MAX_REPORTS];
static volatile int num_seen = 0;
static volatile int num_accepted = 0;
static volatile int num_unexpected = 0;

// For the self test
static volatile int self_test = 0;
static volatile int self_test_reports = 0;

// Read line number line_no of a file without leading white space and newline
CT_NO_MSAN static void read_source_line(char *text, int size, const char *file, int line_no) {
	text[0] = 0;
	FILE *fp = fopen(file, "r");
	if (!fp) {
		return;
	}
	char buf[512] = "";
	for (int i = 0; i < line_no; i++) {
		if (!fgets(buf, sizeof(buf), fp)) {
			buf[0] = 0;
			break;
		}
	}
	fclose(fp);
	buf[strcspn(buf, "\r\n")] = 0;
	snprintf(text, size, "%s", buf + strspn(buf, " \t"));
}

CT_NO_MSAN static int has_suffix(const char *text, const char *suffix) {
	size_t len = strlen(text);
	size_t n = strlen(suffix);
	return len >= n && !strcmp(text + len - n, suffix);
}

CT_NO_MSAN static int is_accepted(const char *file, const char *func, const char *text) {
	if (!has_suffix(func, "_sign") && !has_suffix(func, "sign_impl")) {
		return 0;
	}
	for (size_t i = 0; i < sizeof(accepted) / sizeof(accepted[0]); i++) {
		if (!strcmp(file, accepted[i].file) && !strcmp(text, accepted[i].line)) {
			return 1;
		}
	}
	return 0;
}

CT_NO_MSAN static void handle_report(void *pc) {
	if (self_test) {
		self_test_reports++;
		return;
	}
	for (int i = 0; i < num_seen; i++) {
		if (seen[i] == pc) {
			return;
		}
	}
	if (num_seen == MAX_REPORTS) {
		return;
	}
	seen[num_seen++] = pc;

	// Contains a string for every inlined function, innermost first. Terminated by an empty string.
	static char frames[8192];
	memset(frames, 0, sizeof(frames));
	__sanitizer_symbolize_pc((char *)pc - 1, "%s|%l|%f", frames, sizeof(frames) - 1);

	int first = 1;
	for (char *frame = frames; *frame; frame += strlen(frame) + 1) {
		char file[512], func[256], text[512];
		int line_no = 0;
		if (sscanf(frame, "%511[^|]|%d|%255s", file, &line_no, func) != 3) {
			if (first) {
				break;
			}
			continue;
		}
		const char *base = strrchr(file, '/') ? strrchr(file, '/') + 1 : file;
		read_source_line(text, sizeof(text), file, line_no);

		if (first) {
			if (is_accepted(base, func, text)) {
				num_accepted++;
				printf("  accepted: %s:%d in %s: %s\n", base, line_no, func, text);
				return;
			}
			num_unexpected++;
			if (num_unexpected > MAX_PRINT) {
				return;
			}
			printf("  LEAK: %s:%d in %s: %s\n", base, line_no, func, text);
			first = 0;
		} else {
			printf("        inlined in %s:%d in %s\n", base, line_no, func);
		}
	}
	if (first) {
		num_unexpected++;
		printf("  LEAK: unknown location %p. Is llvm-symbolizer installed?\n", pc);
	}
}

void __wrap___msan_warning(void);
void __wrap___msan_warning_with_origin(uint32_t origin);

CT_NO_MSAN void __wrap___msan_warning(void) {
	handle_report(__builtin_return_address(0));
}

CT_NO_MSAN void __wrap___msan_warning_with_origin(uint32_t origin) {
	(void)origin;
	handle_report(__builtin_return_address(0));
}

// Functions of the C library such as memcmp use the original report function. Stop if these use a secret.
const char *__msan_default_options(void);
CT_NO_MSAN const char *__msan_default_options(void) {
	return "halt_on_error=1";
}

/**
 * Shadow utilities. Not instrumented.
 */

CT_NO_MSAN void ct_msan_barrier(void *ptr, size_t size) {
	uint8_t *shadow = (uint8_t *)CT_SHADOW(ptr);
	uint8_t any = 0;
	for (size_t i = 0; i < size; i++) {
		any |= shadow[i];
	}
	memset(shadow, any ? 0xff : 0, size);
}

// Count the number of GF(16) elements, or bytes for other fields, that do not have any secret bit
CT_NO_MSAN static int count_public(const uint8_t *ptr, size_t size) {
	const uint8_t *shadow = (const uint8_t *)CT_SHADOW(ptr);
	int count = 0;
	for (size_t i = 0; i < size; i++) {
#if SNOVA_q == 16
		count += !(shadow[i] & 0xf) + !(shadow[i] >> 4);
#else
		count += !shadow[i];
#endif
	}
	return count;
}

/**
 * Self test. All of these functions leak x, and MSan must report this.
 */

static volatile int sink;
static const uint8_t leak_table[256] = {1, 2, 3};

__attribute__((noinline)) static void leak_branch(uint32_t x) {
	if (x & 4) {
		sink = 1;
	}
}

__attribute__((noinline)) static void leak_index(uint32_t x) {
	sink = leak_table[x & 0xff];
}

__attribute__((noinline)) static void leak_barrier(uint32_t x) {
	uint32_t mask = -(x & 1);
	CT_MSAN_BARRIER(mask);
	if (mask & 4) {
		sink = 1;
	}
}

#if defined(__AVX2__)
// The secret is moved from byte 0 to byte 5
__attribute__((noinline)) static void leak_shuffle_data(uint32_t x) {
	__m128i idx = _mm_setr_epi8(1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1);
	leak_branch((uint32_t)_mm_extract_epi8(_mm_shuffle_epi8(_mm_cvtsi32_si128((int)(x & 0xff)), idx), 5));
}

__attribute__((noinline)) static void leak_shuffle_index(uint32_t x) {
	__m256i table = _mm256_set1_epi64x(0x0706050403020100ll);
	__m256i res = _mm256_shuffle_epi8(table, _mm256_set1_epi8((char)(x & 1)));
	leak_branch((uint32_t)_mm256_extract_epi8(res, 9));
}
#endif

#if defined(__AVX2__) && defined(__GFNI__)
__attribute__((noinline)) static void leak_gfni(uint32_t x) {
	__m256i a = _mm256_gf2p8mul_epi8(_mm256_set1_epi8((char)(x & 1)), _mm256_set1_epi8(0x55));
	a = _mm256_gf2p8affine_epi64_epi8(a, _mm256_set1_epi64x(0x0102040810204080ll), 0);
	leak_branch((uint32_t)_mm256_extract_epi8(a, 9));
}
#endif

#if defined(__aarch64__) && defined(__ARM_NEON)
// The secret is moved from byte 0 to byte 5
__attribute__((noinline)) static void leak_tbl_data(uint32_t x) {
	static const uint8_t idx[16] = {1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
	uint8x16_t res = vqtbl1q_u8(vreinterpretq_u8_u32(vdupq_n_u32(x & 0xff)), vld1q_u8(idx));
	leak_branch(vgetq_lane_u8(res, 5));
}

__attribute__((noinline)) static void leak_tbl_index(uint32_t x) {
	uint8x16_t table = vreinterpretq_u8_u64(vdupq_n_u64(0x0706050403020100ull));
	uint8x16_t res = vqtbl1q_u8(table, vdupq_n_u8((uint8_t)(x & 1)));
	leak_branch(vgetq_lane_u8(res, 9));
}

// The secret is moved from bit 0 to bit 4 of byte 1
__attribute__((noinline)) static void leak_sli(uint32_t x) {
	uint8x16_t res = vsliq_n_u8(vdupq_n_u8(0), vdupq_n_u8((uint8_t)(x & 1)), 4);
	leak_branch((uint32_t)vgetq_lane_u8(res, 1) >> 2);
}

// The secret is moved from bit 3 to bit 2
__attribute__((noinline)) static void leak_shl(uint32_t x) {
	uint32x4_t res = vshlq_u32(vdupq_n_u32(x & 8), vdupq_n_s32(-1));
	leak_branch(vgetq_lane_u32(res, 2));
}
#endif

static const struct {
	const char *name;
	void (*func)(uint32_t x);
} self_tests[] = {
	{"branch", leak_branch},
	{"index", leak_index},
	{"barrier", leak_barrier},
#if defined(__AVX2__)
	{"shuffle data", leak_shuffle_data},
	{"shuffle index", leak_shuffle_index},
#endif
#if defined(__AVX2__) && defined(__GFNI__)
	{"gfni", leak_gfni},
#endif
#if defined(__aarch64__) && defined(__ARM_NEON)
	{"tbl data", leak_tbl_data},
	{"tbl index", leak_tbl_index},
	{"sli", leak_sli},
	{"shl", leak_shl},
#endif
};

static int run_self_tests(void) {
	int fail = 0;

	self_test = 1;
	for (size_t i = 0; i < sizeof(self_tests) / sizeof(self_tests[0]); i++) {
		for (int secret = 0; secret < 2; secret++) {
			uint32_t x = 0x5a;
			if (secret) {
				__msan_poison(&x, sizeof(x));
			}
			self_test_reports = 0;
			self_tests[i].func(x);
			if ((self_test_reports > 0) != secret) {
				printf("  SELF TEST FAILED: %s, %s\n", self_tests[i].name, secret ? "leak not detected" : "false report");
				fail = 1;
			}
		}
	}
	self_test = 0;

	return fail;
}

/**
 * Secrets must still be marked as secret once these arrive at the output. If not, then MSan lost track of the secrets and the
 * test is not valid.
 */
static int check_tainted(const char *name, const uint8_t *ptr, size_t size) {
	int num = count_public(ptr, size);
	if (num) {
		printf("  TAINT LOST: %d elements of the %s do not depend on a secret according to MSan\n", num, name);
	}
	return num != 0;
}

// Returns non-zero if the function failed. Its result is public, even if MSan considers it to be secret.
static int check_result(const char *name, int res) {
	__msan_unpoison(&res, sizeof(res));
	if (res) {
		printf("  FAILED: %s returned %d\n", name, res);
	}
	return res != 0;
}

#define TEXT_LEN 64

static uint8_t pk[BYTES_PK];
static uint8_t sk[BYTES_SK];
static uint8_t sig[BYTES_SIGNATURE];
#if SNOVA_OPT != 5
static expanded_SK skx;
static expanded_PK pkx;
#endif

int main(void) {
	uint8_t entropy[48] = {0};
	uint8_t seed[SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE];
	uint8_t salt[BYTES_SALT];
	uint8_t text[TEXT_LEN];
	uint8_t digest[BYTES_DIGEST];
	int res;
	int fail = 0;

	setvbuf(stdout, NULL, _IOLBF, 0);
	printf("%s, SNOVA_OPT=%d\n", CRYPTO_ALGNAME, SNOVA_OPT);

	if (run_self_tests()) {
		return 2;
	}

	randombytes_init(entropy, NULL, 256);

	for (int i = 0; i < CT_TESTS && !fail; i++) {
		randombytes(seed, sizeof(seed));
		randombytes(salt, sizeof(salt));
		randombytes(text, sizeof(text));
		shake256(digest, BYTES_DIGEST, text, TEXT_LEN);

		// Key generation. The public key is public, including its hash in the secret key.
		__msan_poison(seed + SEED_LENGTH_PUBLIC, SEED_LENGTH_PRIVATE);
		res = SNOVA_NAMESPACE(genkeys)(pk, sk, seed);
		if (check_result("genkeys", res)) {
			fail = 1;
			break;
		}
		fail |= check_tainted("public key", pk + SEED_LENGTH_PUBLIC, NUMGF_PK / PACK_GF * PACK_BYTES);
		fail |= check_tainted("secret key", sk + SEED_LENGTH_PUBLIC, SEED_LENGTH_PRIVATE);
		__msan_unpoison(pk, sizeof(pk));
		__msan_unpoison(sk, SEED_LENGTH_PUBLIC);
		__msan_unpoison(sk + SEED_LENGTH_PUBLIC + SEED_LENGTH_PRIVATE, BYTES_PK_HASH);

		// Sign. The salt is secret until the signature is published, as in sign.c.
		__msan_poison(salt, sizeof(salt));
#if SNOVA_OPT == 5
		const expanded_SK *pskx = (const expanded_SK *)sk;
#else
		const expanded_SK *pskx = &skx;
		res = SNOVA_NAMESPACE(sk_expand)(&skx, sk);
		if (check_result("sk_expand", res)) {
			fail = 1;
			break;
		}
#endif
		res = SNOVA_NAMESPACE(sign)(pskx, sig, digest, BYTES_DIGEST, salt);
		if (check_result("sign", res)) {
			fail = 1;
			break;
		}
		fail |= check_tainted("signature", sig, NUMGF_SIGNATURE / PACK_GF * PACK_BYTES);
		__msan_unpoison(sig, sizeof(sig));

		// Verify only has public input
#if SNOVA_OPT == 5
		const expanded_PK *ppkx = (const expanded_PK *)pk;
#else
		const expanded_PK *ppkx = &pkx;
		// The result is not unpoisoned here, as it must not depend on a secret
		res = SNOVA_NAMESPACE(pk_expand)(&pkx, pk);
		if (res) {
			printf("  FAILED: pk_expand returned %d\n", res);
			fail = 1;
			break;
		}
#endif
		if (SNOVA_NAMESPACE(verify)(ppkx, sig, digest, BYTES_DIGEST)) {
			printf("  FAILED: valid signature rejected\n");
			fail = 1;
		}
		sig[i % BYTES_SIGNATURE] ^= 1;
		if (!SNOVA_NAMESPACE(verify)(ppkx, sig, digest, BYTES_DIGEST)) {
			printf("  FAILED: forged signature accepted\n");
			fail = 1;
		}
	}

	if (num_unexpected > MAX_PRINT) {
		printf("  ... and %d more\n", num_unexpected - MAX_PRINT);
	}
#if SNOVA_OPT != 0
	// Starting over depends on a secret. If this is not reported then MSan lost track of the secrets.
	if (!num_accepted) {
		printf("  TAINT LOST: there are no accepted reports\n");
		fail = 1;
	}
#endif
	fail |= num_unexpected > 0;
	printf("%s: %d unexpected and %d accepted reports\n", fail ? "FAIL" : "PASS", num_unexpected, num_accepted);

	return fail;
}
