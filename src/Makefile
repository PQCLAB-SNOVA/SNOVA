# Variables that can be set on the command line:
#   OPT   implementation: REF, OPT, NEON, AVX2, GFNI, MEM or TINYMEM
#         (default: GFNI, AVX2, NEON or OPT, whichever the target supports)
#   ARCH  target for -march (default native)
#   TUNE  target for -mtune (default ARCH), e.g. cortex-a76
#   PARAM parameter set, see snova_params.h (default SNOVA_I_S_AES). Without the suffix _AES, SHAKE is used
#   P     extra compiler flags, e.g. SNOVA parameters
#   LIBS  extra libraries, e.g. -lcrypto
#
# Targets: kat, speed, stack (stack usage), ct_msan, ct_valgrind and clean. The default is kat and speed.

ARCH ?= native
TUNE ?= $(ARCH)
CC = gcc

PARAM ?= SNOVA_I_S_AES

# Valgrind does not support all instructions of recent x86 processors, so do not use native there
IS_ARM := $(filter aarch64% arm64%, $(shell $(CC) -dumpmachine 2>/dev/null))
VG_ARCH = $(if $(and $(filter native, $(ARCH)),$(if $(IS_ARM),,x86)),skylake,$(ARCH))
VG_TUNE = $(if $(filter native, $(ARCH)),$(VG_ARCH),$(TUNE))

# Select the fastest variant that the compiler enables for -march, using the Valgrind target for ct_valgrind
ifeq ($(origin OPT), undefined)
DETECT_ARCH := $(if $(filter ct_valgrind, $(MAKECMDGOALS)),$(VG_ARCH),$(ARCH))
CPU_MACROS := $(shell $(CC) -march=$(DETECT_ARCH) -dM -E -x c /dev/null 2>/dev/null)
ifneq ($(and $(findstring __GFNI__,$(CPU_MACROS)),$(findstring __AVX2__,$(CPU_MACROS))),)
OPT := GFNI
else ifneq ($(findstring __AVX2__,$(CPU_MACROS)),)
OPT := AVX2
else ifneq ($(and $(findstring __aarch64__,$(CPU_MACROS)),$(findstring __ARM_NEON,$(CPU_MACROS))),)
OPT := NEON
else
OPT := OPT
endif
$(info Selected OPT=$(OPT) for -march=$(DETECT_ARCH))
endif

CFLAGS = -std=c11 -I./abq -Wall -Wextra -Wpedantic -Wredundant-decls -Wshadow -Wvla -Wpointer-arith -O3 -march=$(ARCH) -mtune=$(TUNE)
# A name in P takes precedence
ifeq ($(findstring SNOVA_NAME,$(P)),)
CFLAGS += -DSNOVA_NAME=$(PARAM)
endif

ifeq ($(OPT), REF)
OBJS = build/snova_ref.o build/symmetric_ref.o
CFLAGS += -DSNOVA_OPT=0
else ifeq ($(OPT), OPT)
OBJS = build/snova_opt.o build/symmetric.o
CFLAGS += -DSNOVA_OPT=10
else ifeq ($(OPT), NEON)
OBJS = build/snova_neon.o build/symmetric.o
CFLAGS += -DSNOVA_OPT=11 -fPIC -DUSE_OPENSSL
LIBS = -lcrypto
else ifeq ($(OPT), AVX2)
OBJS = build/snova_avx2.o build/symmetric_avx2.o
CFLAGS += -DSNOVA_OPT=20
else ifeq ($(OPT), GFNI)
OBJS = build/snova_gfni.o build/symmetric_avx2.o
CFLAGS += -DSNOVA_OPT=21
else ifeq ($(OPT), MEM)
OBJS = build/snova_memopt.o build/symmetric.o
CFLAGS += -DSNOVA_OPT=5
else ifeq ($(OPT), TINYMEM)
OBJS = build/snova_tinymem.o
CFLAGS += -DSNOVA_OPT=5
else
$(error OPT=$(OPT) is not supported)
endif

OBJS += build/rng.o build/sign.o build/aes.o
HDRS = api.h rng.h symmetric.h snova.h snova_params.h
# LIBS = -lcrypto

.PHONY: all clean kat speed stack ct_msan ct_valgrind

all: kat speed

clean:
	rm -rf build *.req *.rsp *.log

build build/ct_msan build/ct_valgrind:
	mkdir -p $@

build/%.o: %.c $(HDRS) | build
	$(CC) $(CFLAGS) $(P) -o $@ -c $<

build/PQCgenKAT_sign: $(OBJS) build/PQCgenKAT_sign.o
	$(CC) $(CFLAGS) -o $@ $^ $(LIBS)

build/speed: $(OBJS) build/speed.o
	$(CC) $(CFLAGS) -o $@ $^ $(LIBS)

kat: build/PQCgenKAT_sign
	./build/PQCgenKAT_sign

speed: build/speed
	@./build/speed

# Stack usage of the NIST API functions. With -z now the dynamic linker does not use the stack during the measurement.
# The linkers of macOS and Windows do not support this option.
STACK_LDFLAGS = $(shell echo 'int main(void) { return 0; }' | $(CC) -x c - -Wl,-z,now -o /dev/null 2>/dev/null && echo -Wl,-z,now)

build/stack: $(OBJS) build/stack.o
	$(CC) $(CFLAGS) -pthread $(STACK_LDFLAGS) -o $@ $^ $(LIBS)

stack: build/stack
	@./build/stack

# Constant time test using the clang MemorySanitizer. See ct_msan.c
CT_CC = clang
CT_CFLAGS = -std=gnu11 -Wall -Wextra -O3 -g -march=$(ARCH) -mtune=$(TUNE) $(filter -DSNOVA_OPT=% -DSNOVA_NAME=%, $(CFLAGS))
CT_CFLAGS += -fsanitize=memory -fsanitize-recover=memory
# Passing a secret as an argument is not a leak
CT_CFLAGS += -fno-sanitize-memory-param-retval
# All reports must use the functions that are replaced by ct_msan.c
CT_CFLAGS += -mllvm -msan-instrumentation-with-call-threshold=-1
# Only report the use of secrets, not the use of uninitialized variables
CT_CFLAGS += -mllvm -msan-poison-stack=0 -mllvm -msan-poison-undef=0
# MSan only shifts the shadow for a multiplication by a constant. Otherwise the shadows of the operands are combined, ignoring
# that the product moves the bits. Recent SLP vectorizers combine a shift x << c with multiplications in a vector
# multiplication by 2^c, so the shadow of the shifted lanes ends up in the wrong bits and secrets are lost. Older clang versions
# do not have this option.
CT_SLP_FLAG = -mllvm -slp-copyable-elements=false
CT_CFLAGS += $(shell $(CT_CC) $(CT_SLP_FLAG) -x c -c /dev/null -o /dev/null 2>/dev/null && echo $(CT_SLP_FLAG))
CT_CFLAGS += -I. -I./abq -include ct_msan.h
CT_LDFLAGS = -Wl,--wrap=__msan_warning,--wrap=__msan_warning_with_origin
CT_OBJS = $(patsubst build/%, build/ct_msan/%, $(filter-out build/sign.o, $(OBJS))) build/ct_msan/ct_msan.o

# Replace the barriers, and stop if there is any other inline assembly
build/ct_msan/%.o: %.c $(HDRS) ct_msan.h ct_msan.sed | build/ct_msan
	@(echo '#line 1 "$<"'; sed -E -f ct_msan.sed $<) > $(@:.o=.c)
	@! grep -nE '\b(__asm__|__asm|asm)\b *(__volatile__|volatile)? *\(' $(@:.o=.c)
	$(CT_CC) $(CT_CFLAGS) $(P) -o $@ -c $(@:.o=.c)

build/ct_msan/ct_msan: $(CT_OBJS)
	$(CT_CC) $(CT_CFLAGS) $(CT_LDFLAGS) -o $@ $^ $(LIBS)

ct_msan: build/ct_msan/ct_msan
	@./build/ct_msan/ct_msan

# Constant time test using Valgrind, with the known reports in the file constant_time. Also use CC=clang to test clang.
VG_TESTS = 32
VG_CFLAGS = $(filter-out -march=% -mtune=%, $(CFLAGS)) -march=$(VG_ARCH) -mtune=$(VG_TUNE) -g
VG_CFLAGS += -DVALGRIND -DMAX_TESTS=$(VG_TESTS) -DDURATION=3600
VG_FLAGS = --max-stackframe=6000000 --suppressions=constant_time --error-exitcode=1 -s
VG_OBJS = $(patsubst build/%, build/ct_valgrind/%, $(OBJS)) build/ct_valgrind/speed.o

build/ct_valgrind/%.o: %.c $(HDRS) | build/ct_valgrind
	$(CC) $(VG_CFLAGS) $(P) -o $@ -c $<

build/ct_valgrind/speed: $(VG_OBJS)
	$(CC) $(VG_CFLAGS) -o $@ $^ $(LIBS)

ifeq ($(OPT), GFNI)
ct_valgrind:
	$(error Valgrind does not support GFNI, use ct_msan)
else
ct_valgrind: build/ct_valgrind/speed constant_time
	valgrind $(VG_FLAGS) ./build/ct_valgrind/speed
endif
