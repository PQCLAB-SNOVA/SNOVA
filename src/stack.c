// SPDX-License-Identifier: MIT

/**
 * Measures the stack usage of the NIST API functions. Works on any system with POSIX threads and GCC or clang.
 *
 * Each function is called from a thread with a large stack. The part of the stack that is not in use is filled with a known byte
 * before the call. The deepest byte that is overwritten gives the stack usage, including the return address and everything that is
 * called, such as randombytes. The buffers for the keys, message and signature are not on this stack.
 *
 * To run it, use
 *
 * make clean stack
 *
 * The output is a single table row: the name, the word "stack", and the stack usage in bytes of KeyGen, Sign and Verify. Each
 * figure is the largest over NUM_TESTS keys and messages.
 *
 * Link with -z now where this is supported. Otherwise the stack usage includes that of the dynamic linker, which resolves
 * functions on the first call.
 */

#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "api.h"
#include "rng.h"

// The stack usage that can be measured, and the size of the part of the stack that is not measured
#define STACK_SIZE ((size_t)48 << 20)
#define STACK_EXTRA ((size_t)1 << 20)
#define TEXT_LEN 64
#define NUM_TESTS 12

static uint8_t pk[CRYPTO_PUBLICKEYBYTES];
static uint8_t sk[CRYPTO_SECRETKEYBYTES];
static uint8_t sm[CRYPTO_BYTES + TEXT_LEN];
static uint8_t text[TEXT_LEN];
static uint8_t text1[CRYPTO_BYTES + TEXT_LEN];
static unsigned long long smlen, len1;

enum { KEYGEN, SIGN, VERIFY, NUM_FUNCTIONS };

static size_t usage[NUM_FUNCTIONS];

/**
 * The stack pointer of the caller. The stack below it is not in use.
 */
static __attribute__((noinline)) uint8_t *stack_pointer(void) {
#if defined(__clang__) && defined(__aarch64__)
	// Here clang returns the address of the saved frame pointer and return address instead
	return (uint8_t *)__builtin_frame_address(0) + 16;
#else
	return __builtin_dwarf_cfa();
#endif
}

static __attribute__((noinline)) int measure(int function, uint8_t fill) {
	// Align the stack pointer, as the stack usage can depend on it
	_Alignas(64) volatile uint8_t align = 0;
	(void)align;

	// Use volatile, as a call of memset would use the stack that is being filled. Start at the top, as some systems can only
	// extend the stack one page at a time.
	volatile uint8_t *stack = stack_pointer() - STACK_SIZE;
	for (size_t i = STACK_SIZE; i > 0; i--) {
		stack[i - 1] = fill;
	}

	int res;
	if (function == KEYGEN) {
		res = crypto_sign_keypair(pk, sk);
	} else if (function == SIGN) {
		res = crypto_sign(sm, &smlen, text, TEXT_LEN, sk);
	} else {
		res = crypto_sign_open(text1, &len1, sm, smlen, pk);
	}

	size_t unused = 0;
	while (unused < STACK_SIZE && stack[unused] == fill) {
		unused++;
	}
	if (STACK_SIZE - unused > usage[function]) {
		usage[function] = STACK_SIZE - unused;
	}
	return res;
}

/**
 * Returns NULL if all tests pass
 */
static void *run_tests(void *arg) {
	for (int i = 0; i < NUM_TESTS; i++) {
		// Use two values, as the deepest bytes may be overwritten with the same value
		uint8_t fill = i % 2 ? 0x5a : 0xa5;
		text[0] = i;

		int res = measure(KEYGEN, fill);
		res |= measure(SIGN, fill);
		res |= measure(VERIFY, fill);
		if (res || len1 != TEXT_LEN || memcmp(text, text1, TEXT_LEN)) {
			return arg;
		}
	}
	return NULL;
}

static void print_number(size_t n) {
	if (n >= 1000) {
		print_number(n / 1000);
		printf(",%03u", (unsigned)(n % 1000));
	} else {
		printf("%u", (unsigned)n);
	}
}

int main(void) {
	uint8_t seed[48] = {0};
	pthread_attr_t attr;
	pthread_t thread;
	void *failed;

	randombytes_init(seed, NULL, 256);

	if (pthread_attr_init(&attr) || pthread_attr_setstacksize(&attr, STACK_SIZE + STACK_EXTRA) ||
	        pthread_create(&thread, &attr, run_tests, seed) || pthread_join(thread, &failed)) {
		printf("%s: cannot create a thread with a large stack\n", CRYPTO_ALGNAME);
		return 1;
	}
	if (failed) {
		printf("%s FAIL\n", CRYPTO_ALGNAME);
		return 1;
	}

	printf("%s &\t stack & \t", CRYPTO_ALGNAME);
	print_number(usage[KEYGEN]);
	printf(" &\t ");
	print_number(usage[SIGN]);
	printf(" &\t ");
	print_number(usage[VERIFY]);
	printf("  \\\\\n");
	return 0;
}
