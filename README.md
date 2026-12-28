# SNOVA

SNOVA is a multivariate signature scheme with small public keys and signatures, submitted to the [NIST Additional Digital Signature Schemes](https://csrc.nist.gov/projects/pqc-dig-sig) standardization process. This repository contains the official C implementations of SNOVA v3.1 (Round 3): the Reference and Optimized implementations, variants using AVX2, GFNI and ARM NEON instructions, and low-memory variants.

The specification is in [`Supporting_Documentation/SNOVA_v3.1.pdf`](Supporting_Documentation/SNOVA_v3.1.pdf). See also the [SNOVA website](https://snova.pqclab.org).

## Quick Start

Building requires a C compiler and `make`; the ARM `NEON` implementation also requires OpenSSL. The primary target platform is Linux on x86 with GCC. Other platforms and compilers should work, but performance may vary, and they may not provide the same level of resistance to side-channel attacks. The optimized implementations resist timing and cache attacks, but not physical attacks such as power analysis and fault injection; see [Side-Channel Attacks](src/README.md#side-channel-attacks).

To generate the Known Answer Test (KAT) files and run the benchmark for a single parameter set:
```bash
cd src
make clean all PARAM=SNOVA_I_B
```
Alternatively, you can specify the parameters and optimization level explicitly:
```bash
make clean all OPT=AVX2 P="-D SNOVA_v=27 -D SNOVA_o=4 -D SNOVA_q=16 -D SNOVA_l=4 -D SNOVA_r=6 -D SNOVA_m1=5 -D SNOVA_NAME=SNOVA_I_B"
```

`PARAM` is the name of a parameter set, see [Parameters](#parameters). Without `PARAM`, `SNOVA_I_S_AES` is used.

To set up all recommended parameter sets for every implementation (requires Python 3), then generate the KAT files and run the benchmarks for one of them:

```bash
cd dist
make
cd avx2
make kat speed
```

The official KAT files are available in the [SNOVA_KAT repository](https://github.com/PQCLAB-SNOVA/SNOVA_KAT).

## Implementations

Select an implementation with the `OPT` variable in `src`, or use the corresponding subdirectory generated in `dist`. Without `OPT`, the `src` Makefile selects the fastest of `GFNI`, `AVX2`, `NEON` and `OPT` that the target CPU supports. All implementations produce identical KAT files.

| `OPT` | `dist` directory | Description |
| --- | --- | --- |
| `REF` | `ref` | Reference implementation. Not protected against side-channel attacks, not thread-safe and not intended for production use. |
| `OPT` | `opt` | Optimized C implementation. |
| `NEON` | `neon` | Optimized using NEON instructions, for 64-bit ARM. Uses OpenSSL for AES (requires `libssl-dev`). |
| `AVX2` | `avx2` | Optimized using AVX2 instructions. |
| `GFNI` | `gfni` | Optimized using GFNI instructions. Requires a CPU with GFNI support. |
| `MEM` | `mem` | Much smaller stack usage; on x86 a few times slower than `OPT`, `AVX2` and `GFNI`. |
| `TINYMEM` | `tiny` | Smallest stack usage, at the cost of additional computation. |

See [`src/README.md`](src/README.md) for all build options.

## Repository Structure

| Directory | Contents |
| --- | --- |
| [`src`](src) | The SNOVA v3.1 C implementations. |
| [`dist`](dist) | Tools that generate all recommended parameter sets, each in its own subdirectory. |
| [`sage`](sage) | A SageMath implementation of SNOVA and additional SageMath scripts. |
| [`liboqs`](liboqs) | The files required for integration with [liboqs](https://github.com/open-quantum-safe/liboqs). |
| [`Supporting_Documentation`](Supporting_Documentation) | The SNOVA v3.1 specification. |

For more information, see the README files in the respective directories.

## Parameters

The recommended parameter sets are listed below. SL is the NIST security level; sizes are in bytes. For all parameter sets, the secret key is 96 bytes: a 16-byte public seed, a 32-byte private seed and a 48-byte hash of the public key.

| SL | Name | (v, o, q, l, r, m<sub>1</sub>, m<sub>2</sub>) | \|pk\| | \|sig\| | \|pk\| + \|sig\| |
| --- | --- | --- | ---: | ---: | ---: |
| I | SNOVA_I_K | (29, 3, 16, 4, 8, 5, 96) | 376 | 528 | 904 |
| I | SNOVA_I_B | (27, 4, 16, 4, 6, 5, 96) | 656 | 388 | 1044 |
| I | SNOVA_I_S | (27, 5, 16, 4, 4, 5, 80) | 1016 | 272 | 1288 |
| III | SNOVA_III_K | (38, 4, 16, 4, 8, 7, 128) | 912 | 688 | 1600 |
| III | SNOVA_III_B | (38, 5, 16, 4, 6, 7, 120) | 1416 | 532 | 1948 |
| III | SNOVA_III_S | (38, 6, 16, 4, 5, 7, 120) | 2032 | 456 | 2488 |
| V | SNOVA_V_K | (40, 4, 16, 5, 8, 6, 160) | 1216 | 896 | 2112 |
| V | SNOVA_V_B | (40, 5, 16, 5, 6, 6, 150) | 1891 | 691 | 2582 |
| V | SNOVA_V_S | (40, 6, 16, 5, 5, 6, 150) | 2716 | 591 | 3307 |

Within each security level, the `K` variant has the smallest public key, the `S` variant has the smallest signature, and the `B` variant is a balance between the two.

Each parameter set is available in two versions that differ in how the public key is expanded: the names in the table use SHAKE, and the names with the suffix `_AES`, such as `SNOVA_I_B_AES`, use AES-CTR. Key and signature sizes are the same for both.

## Performance

Median CPU cycles over 2048 benchmark runs for the AVX2 and GFNI implementations, measured on an Intel Core Ultra 7 265K (Arrow Lake) at 3.9 GHz with Turbo Boost disabled, using GCC 13.3.0. To run the benchmarks on your own system, use `make speed` as described in [Quick Start](#quick-start).

| SL | Variant | KeyGen (AVX2) | Sign (AVX2) | Verify (AVX2) | KeyGen (GFNI) | Sign (GFNI) | Verify (GFNI) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| I | SNOVA_I_K | 117,660 | 268,272 | 144,967 | 109,245 | 198,504 | 122,675 |
| I | SNOVA_I_K_AES | 37,889 | 184,275 | 65,888 | 29,379 | 115,946 | 43,173 |
| I | SNOVA_I_B | 114,730 | 236,396 | 126,783 | 105,297 | 178,454 | 110,740 |
| I | SNOVA_I_B_AES | 39,591 | 156,955 | 52,574 | 30,528 | 101,887 | 36,085 |
| I | SNOVA_I_S | 126,995 | 217,967 | 121,572 | 115,011 | 175,637 | 113,447 |
| I | SNOVA_I_S_AES | 48,589 | 137,810 | 43,095 | 35,797 | 93,964 | 34,364 |
| III | SNOVA_III_K | 286,557 | 565,863 | 335,651 | 265,446 | 429,705 | 287,150 |
| III | SNOVA_III_K_AES | 89,311 | 364,794 | 140,004 | 70,068 | 232,947 | 92,904 |
| III | SNOVA_III_B | 313,861 | 556,454 | 327,835 | 281,785 | 430,497 | 292,579 |
| III | SNOVA_III_B_AES | 107,196 | 342,901 | 122,505 | 81,022 | 224,536 | 86,843 |
| III | SNOVA_III_S | 339,613 | 565,214 | 326,223 | 302,473 | 454,737 | 300,101 |
| III | SNOVA_III_S_AES | 125,618 | 349,961 | 113,892 | 91,654 | 240,680 | 85,777 |
| V | SNOVA_V_K | 448,270 | 901,185 | 544,799 | 403,541 | 707,109 | 456,834 |
| V | SNOVA_V_K_AES | 154,931 | 615,586 | 248,240 | 114,532 | 415,642 | 168,025 |
| V | SNOVA_V_B | 497,322 | 877,442 | 515,400 | 440,723 | 698,854 | 446,481 |
| V | SNOVA_V_B_AES | 192,191 | 578,179 | 216,655 | 137,042 | 395,509 | 145,066 |
| V | SNOVA_V_S | 534,654 | 896,803 | 516,382 | 464,560 | 708,754 | 455,719 |
| V | SNOVA_V_S_AES | 216,306 | 594,144 | 199,095 | 149,567 | 381,945 | 140,623 |

### GFNI breakdown by step

The table below splits the GFNI timings into separate steps. Here, Sign and Verify exclude expanding the secret and public key, which are listed separately as Expand SK and Expand PK. These figures come from a separate benchmark run, so they differ slightly from the table above.

| SL | Variant | KeyGen | Expand SK | Sign | Expand PK | Verify |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| I | SNOVA_I_K | 112,013 | 116,814 | 68,807 | 94,958 | 25,073 |
| I | SNOVA_I_K_AES | 28,537 | 36,663 | 68,948 | 17,024 | 25,271 |
| I | SNOVA_I_B | 108,066 | 110,918 | 57,636 | 90,981 | 17,717 |
| I | SNOVA_I_B_AES | 30,464 | 35,378 | 57,848 | 18,277 | 17,740 |
| I | SNOVA_I_S | 117,671 | 119,467 | 45,132 | 97,820 | 12,916 |
| I | SNOVA_I_S_AES | 35,940 | 40,509 | 45,384 | 21,195 | 12,955 |
| III | SNOVA_III_K | 269,607 | 288,545 | 118,185 | 232,056 | 49,286 |
| III | SNOVA_III_K_AES | 69,940 | 91,035 | 118,592 | 39,537 | 49,899 |
| III | SNOVA_III_B | 287,436 | 312,230 | 99,749 | 248,540 | 37,158 |
| III | SNOVA_III_B_AES | 80,478 | 103,389 | 100,873 | 47,215 | 37,218 |
| III | SNOVA_III_S | 307,313 | 327,671 | 105,477 | 258,126 | 33,941 |
| III | SNOVA_III_S_AES | 91,001 | 111,915 | 104,221 | 48,347 | 34,033 |
| V | SNOVA_V_K | 403,848 | 452,687 | 216,505 | 345,278 | 100,790 |
| V | SNOVA_V_K_AES | 111,240 | 161,916 | 216,539 | 63,310 | 102,135 |
| V | SNOVA_V_B | 441,775 | 492,241 | 167,852 | 369,706 | 68,093 |
| V | SNOVA_V_B_AES | 135,804 | 187,698 | 167,771 | 74,105 | 69,131 |
| V | SNOVA_V_S | 468,259 | 514,239 | 158,364 | 385,689 | 62,842 |
| V | SNOVA_V_S_AES | 149,991 | 194,116 | 157,241 | 75,083 | 62,252 |

## Stack Usage and Code Size

The tables below show the stack usage in bytes of the two low-memory implementations for the NIST API functions KeyGen, Sign and Verify, including the `randombytes` DRBG. No heap memory is used, unless AES is provided by [OpenSSL](src/README.md#symmetric-primitives), which allocates heap memory. For comparison, the OPT, AVX2 and GFNI implementations keep the expanded keys on the stack and use between 121 KB and 1.3 MB.

**Method:** the stack is filled with a known byte before the call, and the deepest overwritten byte is found afterwards. Each figure is the largest measured on x86-64 Ubuntu 24.04 (GCC 13.3) and Arch Linux (GCC 16.2), built with `-O3 -march=native` on an Intel Core Ultra 7 155H. These systems and compiler versions differ from those used for the performance measurements above.

**Code size** is in bytes (machine code plus read-only constants), counting only what is reachable from the NIST API functions; the test tools, the `randombytes` DRBG and the C library are not included. Each figure is the largest over the SHAKE and AES versions of the parameter set, measured on the same systems.

### Reduced memory (`OPT=MEM`)

Figures are for the default build (`SNOVA_NO_CLEAR_STACK=0`), which clears secrets from the stack. KeyGen and Sign use the same amount of stack with SHAKE and AES.

The figure in brackets is the saving when built with `-DSNOVA_NO_CLEAR_STACK=1`; where SHAKE and AES differ, it is given as SHAKE / AES. Verify is not affected by this option. The option also reduces the code size by 170 to 217 bytes.

| Name | KeyGen | Sign | Verify (SHAKE) | Verify (AES) | ‖ | Code size |
| --- | ---: | ---: | ---: | ---: | :---: | ---: |
| SNOVA_I_K | 6,024 (-3,136 / -3,184) | 11,272 (-3,168 / -3,216) | 5,064 | 5,016 | ‖ | 88,152 |
| SNOVA_I_B | 6,024 (-3,072 / -3,120) | 11,240 (-3,632) | 4,104 | 4,056 | ‖ | 66,276 |
| SNOVA_I_S | 7,432 (-3,040 / -3,088) | 10,120 (-3,072 / -3,120) | 3,336 | 3,288 | ‖ | 65,837 |
| SNOVA_III_K | 6,376 (-3,072 / -3,120) | 15,464 (-3,248) | 5,736 | 5,688 | ‖ | 86,062 |
| SNOVA_III_B | 8,136 (-3,040 / -3,088) | 14,568 (-3,600) | 4,712 | 4,664 | ‖ | 76,429 |
| SNOVA_III_S | 8,264 (-3,040 / -3,088) | 14,568 (-3,648) | 4,392 | 4,344 | ‖ | 71,655 |
| SNOVA_V_K | 9,032 (-2,872 / -2,912) | 18,472 (-2,752 / -2,800) | 8,584 | 8,536 | ‖ | 106,627 |
| SNOVA_V_B | 9,192 (-2,936 / -2,976) | 18,120 (-2,840 / -2,880) | 7,024 | 6,984 | ‖ | 108,878 |
| SNOVA_V_S | 9,352 (-2,904 / -2,944) | 18,344 (-2,944) | 6,248 | 6,200 | ‖ | 93,008 |

### Smallest memory (`OPT=TINYMEM`)

TINYMEM does not clear secrets from the stack. Sign uses the same amount of stack with SHAKE and AES. For KeyGen they differ by at most 32 bytes, and the table shows the larger figure.

| Name | KeyGen | Sign | Verify (SHAKE) | Verify (AES) | ‖ | Code size |
| --- | ---: | ---: | ---: | ---: | :---: | ---: |
| SNOVA_I_K | 1,432 | 5,568 | 2,168 | 2,168 | ‖ | 59,398 |
| SNOVA_I_B | 1,496 | 5,568 | 1,880 | 1,880 | ‖ | 54,799 |
| SNOVA_I_S | 1,592 | 4,488 | 1,624 | 1,624 | ‖ | 48,069 |
| SNOVA_III_K | 1,592 | 9,120 | 2,168 | 2,200 | ‖ | 66,259 |
| SNOVA_III_B | 1,688 | 8,328 | 1,880 | 1,912 | ‖ | 57,598 |
| SNOVA_III_S | 1,784 | 8,352 | 1,720 | 1,752 | ‖ | 57,173 |
| SNOVA_V_K | 1,880 | 12,800 | 2,616 | 2,616 | ‖ | 81,589 |
| SNOVA_V_B | 1,944 | 11,584 | 2,136 | 2,136 | ‖ | 78,619 |
| SNOVA_V_S | 2,168 | 11,648 | 1,912 | 1,944 | ‖ | 78,173 |

## License

The SNOVA source code is released under the [MIT License](LICENSE). Some files originate from third parties and carry their own notices.

## AI Disclosure

The Reference C implementation was written entirely by hand, without AI assistance. The other C implementations (OPT, NEON, AVX2, GFNI, MEM and TINYMEM) are based on code written by the authors and were optimized with the assistance of Claude Code. The scripts `sage/snova.sage` and `sage/snova.py` are also based on code written by the authors, and were edited by Claude Code to align with the specification.

ChatGPT and Claude Opus were used to edit and refine the language of the Supporting Documentation and README files.

The algorithm description in `sage/snova.pdf` was generated by Claude Code from `snova.sage`. It has not been checked by the authors and is not part of the official specification.

The authors reviewed all AI-assisted contributions and retain full responsibility for the technical content, implementation, correctness and final wording of the submitted materials.
