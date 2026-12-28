/*
NIST-developed software is provided by NIST as a public service. You may use, copy, and distribute copies of the software in any
medium, provided that you keep intact this entire notice. You may improve, modify, and create derivative works of the software
or any portion of the software, and you may copy and distribute such modifications or works. Modified works should carry a
notice stating that you changed the software and should note the date and nature of any such change. Please explicitly
acknowledge the National Institute of Standards and Technology as the source of the software.

NIST-developed software is expressly provided "AS IS." NIST MAKES NO WARRANTY OF ANY KIND, EXPRESS, IMPLIED, IN FACT, OR ARISING
BY OPERATION OF LAW, INCLUDING, WITHOUT LIMITATION, THE IMPLIED WARRANTY OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE,
NON-INFRINGEMENT, AND DATA ACCURACY. NIST NEITHER REPRESENTS NOR WARRANTS THAT THE OPERATION OF THE SOFTWARE WILL BE
UNINTERRUPTED OR ERROR-FREE, OR THAT ANY DEFECTS WILL BE CORRECTED. NIST DOES NOT WARRANT OR MAKE ANY REPRESENTATIONS REGARDING
THE USE OF THE SOFTWARE OR THE RESULTS THEREOF, INCLUDING BUT NOT LIMITED TO THE CORRECTNESS, ACCURACY, RELIABILITY, OR
USEFULNESS OF THE SOFTWARE.

You are solely responsible for determining the appropriateness of using and distributing the software and you assume all risks
associated with its use, including but not limited to the risks and costs of program errors, compliance with applicable laws,
damage to or loss of data, programs or equipment, and the unavailability or interruption of operation. This software is not
intended to be used in any situation where a failure could cause risk of injury or damage to property. The software developed by
NIST employees is not subject to copyright protection within the United States.
*/

/**
 * Changed by the SNOVA team, December 2026: clear secrets from the stack after use, and increment the counters in constant time.
 */

#include "rng.h"

#if 0
#include <openssl/conf.h>
#include <openssl/err.h>
#include <openssl/evp.h>
#endif
#include <string.h>

#include "snova.h"
#include "symmetric.h"

AES256_CTR_DRBG_struct DRBG_ctx;

void AES256_ECB(unsigned char *key, unsigned char *ctr, unsigned char *buffer);

/*
 Clear the stack that was used by one of the functions *_impl. Clearing only the local variables is not sufficient: the compiler can
 store copies elsewhere in the stack frame, and AES256_ECB has the key schedule on the stack, from which the output can be calculated.

 STACK_RNG must be larger than the stack usage of these functions including AES256_ECB, which depends on the AES that is used.
 */
#if defined(USE_OPENSSL)
#define STACK_RNG 4096
#elif defined(__AVX2__) && defined(__AES__)
#define STACK_RNG 1024
#else
#define STACK_RNG 2560
#endif

// The round keys of AES can also remain in the registers
DEFINE_CLEAR_REGS(clear_regs_rng)

// Do not align the array, as this can leave unused bytes above it that are not cleared
static SNOVA_ATTR_NOINLINE NO_STACK_PROTECTOR void clear_stack_rng(void) {
	unsigned char stack[CLEAR_STACK_SIZE(STACK_RNG)];
	clear_regs_rng();
	snova_secure_clear(stack, sizeof(stack));
}

/*
 Increment the big endian counter in ctr[first] to ctr[15]. The state V of the DRBG is secret, so this does not stop at the first byte
 without a carry.
 */
static void increment_counter(unsigned char *ctr, int first) {
	unsigned int carry = 1;

	for (int i = 15; i >= first; i--) {
		carry += ctr[i];
		ctr[i] = carry & 0xff;
		carry >>= 8;
	}
}

/*
 seedexpander_init()
 ctx            - stores the current state of an instance of the seed expander
 seed           - a 32 byte random value
 diversifier    - an 8 byte diversifier
 maxlen         - maximum number of bytes (less than 2**32) generated under this seed and diversifier
 */
int seedexpander_init(AES_XOF_struct* ctx, unsigned char *seed, unsigned char *diversifier, unsigned long maxlen) {
	if (maxlen >= 0x100000000) {
		return RNG_BAD_MAXLEN;
	}

	ctx->length_remaining = maxlen;

	memcpy(ctx->key, seed, 32);

	memcpy(ctx->ctr, diversifier, 8);
	ctx->ctr[11] = maxlen % 256;
	maxlen >>= 8;
	ctx->ctr[10] = maxlen % 256;
	maxlen >>= 8;
	ctx->ctr[9] = maxlen % 256;
	maxlen >>= 8;
	ctx->ctr[8] = maxlen % 256;
	memset(ctx->ctr + 12, 0x00, 4);

	ctx->buffer_pos = 16;
	memset(ctx->buffer, 0x00, 16);

	return RNG_SUCCESS;
}

/*
 seedexpander()
    ctx  - stores the current state of an instance of the seed expander
    x    - returns the XOF data
    xlen - number of bytes to return
 */
static SNOVA_ATTR_NOINLINE int seedexpander_impl(AES_XOF_struct* ctx, unsigned char *x, unsigned long xlen) {
	unsigned long offset;

	if (x == NULL) {
		return RNG_BAD_OUTBUF;
	}
	if (xlen >= ctx->length_remaining) {
		return RNG_BAD_REQ_LEN;
	}

	ctx->length_remaining -= xlen;

	offset = 0;
	while (xlen > 0) {
		if ((long)xlen <= (16 - ctx->buffer_pos)) {  // buffer has what we need
			memcpy(x + offset, ctx->buffer + ctx->buffer_pos, xlen);
			ctx->buffer_pos += xlen;

			return RNG_SUCCESS;
		}

		// take what's in the buffer
		memcpy(x + offset, ctx->buffer + ctx->buffer_pos, 16 - ctx->buffer_pos);
		xlen -= 16 - ctx->buffer_pos;
		offset += 16 - ctx->buffer_pos;

		AES256_ECB(ctx->key, ctx->ctr, ctx->buffer);
		ctx->buffer_pos = 0;

		// increment the counter
		increment_counter(ctx->ctr, 12);
	}

	return RNG_SUCCESS;
}

int seedexpander(AES_XOF_struct* ctx, unsigned char *x, unsigned long xlen) {
	int res = seedexpander_impl(ctx, x, xlen);
	clear_stack_rng();

	return res;
}

#if 0
void handleErrors(void) {
	ERR_print_errors_fp(stderr);
	abort();
}

// Use whatever AES implementation you have. This uses AES from openSSL library
//    key - 256-bit AES key
//    ctr - a 128-bit plaintext value
//    buffer - a 128-bit ciphertext value
void AES256_ECB(unsigned char *key, unsigned char *ctr, unsigned char *buffer) {
	EVP_CIPHER_CTX *ctx;

	int len;

	/* Create and initialise the context */
	if (!(ctx = EVP_CIPHER_CTX_new())) {
		handleErrors();
	}

	if (1 != EVP_EncryptInit_ex(ctx, EVP_aes_256_ecb(), NULL, key, NULL)) {
		handleErrors();
	}

	if (1 != EVP_EncryptUpdate(ctx, buffer, &len, ctr, 16)) {
		handleErrors();
	}

	/* Clean up */
	EVP_CIPHER_CTX_free(ctx);
}
#endif

static SNOVA_ATTR_NOINLINE void randombytes_init_impl(unsigned char *entropy_input, unsigned char *personalization_string) {
	unsigned char seed_material[48];

	memcpy(seed_material, entropy_input, 48);
	if (personalization_string)
		for (int i = 0; i < 48; i++) {
			seed_material[i] ^= personalization_string[i];
		}
	memset(DRBG_ctx.Key, 0x00, 32);
	memset(DRBG_ctx.V, 0x00, 16);
	AES256_CTR_DRBG_Update(seed_material, DRBG_ctx.Key, DRBG_ctx.V);
}

void randombytes_init(unsigned char *entropy_input, unsigned char *personalization_string, int security_strength) {
	(void)security_strength;

	randombytes_init_impl(entropy_input, personalization_string);
	clear_stack_rng();

	// Keep this last. It prevents a tail call to clear_stack_rng, which would then use a different part of the stack
	DRBG_ctx.reseed_counter = 1;
}

static SNOVA_ATTR_NOINLINE int randombytes_impl(unsigned char *x, unsigned long long xlen) {
	unsigned char block[16];
	int i = 0;

	// Without randombytes_init, the output would be the same in every process
	if (DRBG_ctx.reseed_counter == 0) {
		return RNG_NOT_SEEDED;
	}

	while (xlen > 0) {
		// increment V
		increment_counter(DRBG_ctx.V, 0);
		AES256_ECB(DRBG_ctx.Key, DRBG_ctx.V, block);
		if (xlen > 15) {
			memcpy(x + i, block, 16);
			i += 16;
			xlen -= 16;
		} else {
			memcpy(x + i, block, xlen);
			xlen = 0;
		}
	}
	AES256_CTR_DRBG_Update(NULL, DRBG_ctx.Key, DRBG_ctx.V);
	DRBG_ctx.reseed_counter++;

	return RNG_SUCCESS;
}

int randombytes(unsigned char *x, unsigned long long xlen) {
	int res = randombytes_impl(x, xlen);
	clear_stack_rng();

	return res;
}

void AES256_CTR_DRBG_Update(unsigned char *provided_data, unsigned char *Key, unsigned char *V) {
	unsigned char temp[48];

	for (int i = 0; i < 3; i++) {
		// increment V
		increment_counter(V, 0);
		AES256_ECB(Key, V, temp + 16 * i);
	}
	if (provided_data != NULL)
		for (int i = 0; i < 48; i++) {
			temp[i] ^= provided_data[i];
		}
	memcpy(Key, temp, 32);
	memcpy(V, temp + 32, 16);
}
