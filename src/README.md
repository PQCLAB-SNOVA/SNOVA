# SNOVA

This directory contains the official C implementations of the SNOVA signature scheme: a reference implementation and constant-time optimized implementations that include platform-specific and low-memory variants.

## Building

Building SNOVA requires only a C compiler and `make`. OpenSSL is optional, except for `OPT=NEON`, which uses it for AES (see [Symmetric Primitives](#symmetric-primitives)).

The primary target platform is Linux on x86 with GCC and optimization `-O2` or `-O3`. Other platforms and compilers should work, but performance may vary, and they may not provide the same level of resistance to side-channel attacks.

The parameter set is selected by name with the `PARAM` variable. For example:

```bash
make clean all PARAM=SNOVA_III_B
```

The recommended parameter sets are defined in `snova_params.h`:

| Security level | Parameter sets |
| --- | --- |
| I | `SNOVA_I_K`, `SNOVA_I_B`, `SNOVA_I_S` |
| III | `SNOVA_III_K`, `SNOVA_III_B`, `SNOVA_III_S` |
| V | `SNOVA_V_K`, `SNOVA_V_B`, `SNOVA_V_S` |

With these names, the public key is expanded with SHAKE. To use AES-CTR instead, add the suffix `_AES`, e.g. `PARAM=SNOVA_III_B_AES`. The default is `SNOVA_I_S_AES`.

Run `make clean` when changing `PARAM`, `OPT` or `P`, as `make` does not detect that the object files must be rebuilt.

### Other Parameters

The parameters can also be set individually, using `P`:

```bash
make clean all OPT=REF P="-D SNOVA_v=24 -D SNOVA_o=5 -D SNOVA_q=16 -D SNOVA_l=4 -D SNOVA_r=4 -D SNOVA_m1=5 -D SNOVA_NAME=SNOVA_24_5_4"
```

When `SNOVA_q` is given on the command line, `snova_params.h` is not used at all, so the command line must also set `SNOVA_NAME`, which determines the name of the KAT files. In this case the suffix `_AES` has no effect by itself: add `-D AESCTR` to use AES-CTR.

The optimized implementations (OPT, NEON, AVX2, GFNI, MEM and TINYMEM) use precomputed tables and support only the recommended parameter sets; other parameters fail to compile with "Unsupported parameters". The reference implementation (`OPT=REF`) also supports other parameters.

### Optimization Variants

The implementation is selected with the `OPT` variable. Without it, the Makefile picks `GFNI`, `AVX2`, `NEON` or `OPT`, the fastest one that the compiler enables for `-march=$(ARCH)` (by default the build machine):

| Command | Description |
| --- | --- |
| `make OPT=REF` | Reference implementation (`snova_ref.c`). Not intended for production use; provides no protection against side-channel attacks and is not thread-safe. |
| `make OPT=OPT` | Optimized implementation, portable C. |
| `make OPT=NEON` | Optimized using explicit NEON instructions, for 64-bit ARM (AArch64). |
| `make OPT=AVX2` | Further optimized using explicit AVX2 instructions. |
| `make OPT=GFNI` | Further optimized using explicit GFNI instructions. This is the fastest variant. |
| `make OPT=MEM` | Plain C implementation with a substantially reduced memory footprint. On x86, it is a few times slower than the `OPT`, `AVX2` and `GFNI` variants. |
| `make OPT=TINYMEM` | Variant with an even smaller memory footprint, at the cost of additional computation. Intended for severely memory-constrained environments. |

### AArch64 Processors

`OPT=NEON` (`snova_neon.c`) is a port of the AVX2 implementation, with each 256-bit AVX2 vector held in two 128-bit NEON registers. It uses the same precomputed tables (`abq/abq_avx2_*.h`). The matrix multiplications are blocked for the Cortex-A76: 32 columns and up to 6 row pairs at a time, such that all accumulators and tables stay in the 32 NEON registers.

`OPT=NEON` builds with `-D USE_OPENSSL` and links with `-lcrypto`, so AES-CTR uses OpenSSL, which uses the ARMv8 AES instructions where the CPU supports them.

```bash
make clean all CC=aarch64-linux-gnu-gcc ARCH=armv8.2-a TUNE=cortex-a76
```

`speed.c` reports cycles on ARM by assuming a fixed clock of 2.4 GHz (see `CYCLES_PER_NS`).

### Stack Usage

`make stack` measures the stack usage in bytes of the NIST API functions KeyGen, Sign and Verify. It works on any system with POSIX threads and GCC or clang. It takes the same options as the other targets:

```bash
make clean stack OPT=MEM PARAM=SNOVA_I_B
```

The output is a single table row: the name, the word `stack`, and the stack usage in bytes of KeyGen, Sign and Verify. Each figure is the largest over 12 keys and messages. Heap memory is not included. The implementations do not use any, but OpenSSL does (see [Symmetric Primitives](#symmetric-primitives)). See [`stack.c`](stack.c) for the method, and [Stack Usage and Code Size](../README.md#stack-usage-and-code-size) for the results for all parameter sets.

## Symmetric Primitives

The distribution includes implementations of AES and SHAKE. Alternatively, AES can be provided by OpenSSL, which may perform better on platforms without AVX2 support. `OPT=NEON` always uses OpenSSL; for the other variants, enable it with:

```bash
make clean all P="-D USE_OPENSSL" LIBS=-lcrypto
```

OpenSSL allocates heap memory for its cipher contexts, both for the key expansion with AES-CTR and for the `randombytes` DRBG in `rng.c`. With the included implementation of AES, no heap memory is used.

## Side-Channel Attacks

The optimized implementations (OPT, NEON, AVX2, GFNI, MEM and TINYMEM) are designed to run in constant time: no branch or memory address depends on secret data. This is supported only at `-O2` and `-O3`. At other optimization levels (`-O0`, `-O1` and `-Os`), the compiler may generate secret-dependent branches or memory accesses, and the constant-time tests are expected to report them. The reference implementation (`OPT=REF`) is not constant time and is not protected against side-channel attacks. Use it only for testing.

### Scope

The protection covers side channels that can be observed by software: timing, cache and other microarchitectural attacks that depend on branches and memory addresses. The implementations contain no countermeasures against physical attacks:

- **Power and electromagnetic analysis.** No values are masked. For example, the secret matrix T12 is multiplied by the oil values, which are part of the signature.
- **Fault injection.** The vinegar values are not checked, and signatures are not verified before they are returned. Published fault attacks on SNOVA recover the secret key from a few dozen faulty signatures ([Banegas and Villanueva-Polanco, ePrint 2024/1883](https://eprint.iacr.org/2024/1883)).

Applications that must resist physical attacks, for example on embedded devices or smart cards, need additional countermeasures.

### Constant-Time Tests

There are two tests that check for conditional branches and memory addresses that depend on secrets.

**Valgrind** tests the compiled code, using the suppressions in `constant_time`. The suppressions contain line numbers, and must be updated if these change. Valgrind does not support GFNI, and the code is compiled for `skylake` unless `ARCH` is set:

```bash
make clean ct_valgrind OPT=AVX2
make clean ct_valgrind OPT=AVX2 CC=clang
```

On distributions that ship a stripped dynamic linker without debug information, such as Arch Linux, Valgrind exits with "A must-be-redirected function ... was not found". Link the test statically instead:

```bash
make clean ct_valgrind OPT=AVX2 LIBS=-static
```

**MemorySanitizer (MSan)** is an alternative that also supports GFNI and does not depend on source-code line numbers. It requires clang and `llvm-symbolizer` on x86-64 or AArch64 Linux:

```bash
make clean ct_msan OPT=AVX2    # A single implementation, using the parameters set with PARAM or P="..."
make clean ct_msan OPT=NEON    # On AArch64
sh ct_msan.sh                  # All implementations for this architecture and all recommended parameter sets
```

The only accepted report is the start of a new signing attempt when the linear system has no unique solution. See `ct_msan.c` for the list of accepted reports.

MSan does not replace Valgrind:

- MSan checks the code before clang generates machine code, and changes how clang optimizes it. Consequently, it does not detect secret-dependent branches introduced by the compiler. For example, clang creates secret-dependent branches if the `__asm__` statement in `ct_bit_mask` in `snova_opt.c` is removed. Valgrind detects these branches, but MSan does not.
- The test says nothing about the code that is generated by GCC.
- MSan ignores carries in additions and multiplications, and can lose track of a secret. The files `ct_msan.h` and `ct_msan.sed` correct this for the operations that SNOVA uses. New constant-time helper functions should have a name that starts with `ct_`, and new intrinsics that move bits between bytes must be added to `ct_msan.h`.

### Clearing the Stack

The OPT, NEON, AVX2 and GFNI implementations clear secrets from the stack after use. They first clear the registers that are not preserved by a function call, as these may be saved to the stack later. For the MEM implementation, this is optional and enabled by default; disable it with `P="-D SNOVA_NO_CLEAR_STACK=1"`. The TINYMEM implementation does not clear secrets from the stack or the registers.

Clearing the registers requires GCC 11 or clang 15. The `randombytes` DRBG in `rng.c` clears its own stack and registers.

We tested secret clearing for the OPT, MEM, AVX2 and GFNI implementations on Linux on x86 with GCC and Clang at `-O2` and `-O3`, including Clang with `-flto`, and on Windows with MinGW GCC at `-O3`. We tested the NEON implementation on 64-bit ARM, emulated with QEMU, with GCC and Clang at `-O2` and `-O3`. Other platforms and compiler configurations may still leave uncleared secret data on the stack.

### Thread Safety

The optimized implementations are thread-safe. The OPT, NEON, AVX2 and GFNI implementations only read constant tables, which are precomputed by `gen_abq.c` and compiled in from `abq/`; OPT also reads the constant tables in `abq_snova.h`. The MEM and TINYMEM implementations have no global state, apart from the constant tables in `abq_snova.h`.

The reference implementation is not thread-safe. It initializes its global tables on first use without synchronization, so concurrent calls race on the tables and may compute with tables that are not yet complete.

The `randombytes` function in `rng.c`, which is used by the wrappers in `sign.c`, is the NIST test DRBG and is not thread-safe either. Applications should provide their own thread-safe random number generator.

## Compatibility with Round 2 SNOVA

Round 3 expanded the SNOVA parameter space and changed the recommended parameter sets. The core algorithm is the same as in Round 2, but Round 3 also uses fixed ABQ matrices, adds a hash of the public key to the secret key, and changes how T12 is generated. The Round 2 Known Answer Test (KAT) files can still be reproduced by using the corresponding Round 2 parameters and options that revert these changes (`FIXED_ABQ=0`, `HASH_PK=0` and `ROUND2_T12=1`). Only the reference implementation (`OPT=REF`) supports these options. For example:

```bash
make clean kat OPT=REF P="-D SNOVA_v=24 -D SNOVA_o=5 -D SNOVA_q=16 -D SNOVA_l=4 -D SNOVA_r=4 -D SNOVA_m1=5 -D SNOVA_alpha=20 -D FIXED_ABQ=0 -D HASH_PK=0 -D ROUND2_T12=1 -D SNOVA_NAME=SNOVA_24_5_4_SHAKE"
```

This generates the response file `PQCsignKAT_SNOVA_24_5_4_SHAKE.rsp`. To verify that it matches the Round 2 KAT file, set `SNOVA_KAT` to the directory containing the KAT files and run:

```bash
diff PQCsignKAT_SNOVA_24_5_4_SHAKE.rsp \
     "$SNOVA_KAT/Round2/PQCsignKAT_SNOVA_24_5_4_SHAKE_SSK.rsp"
```

No output from `diff` means that the files are identical.
