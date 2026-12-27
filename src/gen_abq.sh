#!/bin/sh
# SPDX-License-Identifier: MIT
#
# Create the precomputed tables abq/abq_opt_*.h, abq/abq_avx2_*.h and abq/abq_gfni_*.h using gen_abq.c. Requires a processor with GFNI.
# Usage: sh gen_abq.sh [output directory, default abq]
#
# Copyright (c) 2026 SNOVA TEAM

set -e

CC=${CC:-gcc}
OUT=${1:-abq}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# name, v, o, l, r, m1
for params in I_K,29,3,4,8,5 I_B,27,4,4,6,5 I_S,27,5,4,4,5 \
	III_K,38,4,4,8,7 III_B,38,5,4,6,7 III_S,38,6,4,5,7 \
	V_K,40,4,5,8,6 V_B,40,5,5,6,6 V_S,40,6,5,5,6; do
	IFS=, read -r name v o l r m1 <<END
$params
END
	lower=$(echo "$name" | tr 'A-Z' 'a-z')
	# target, SNOVA_OPT, symmetric source
	for impl in opt,10,symmetric avx2,20,symmetric_avx2 gfni,21,symmetric_avx2; do
		IFS=, read -r target opt sym <<END
$impl
END
		$CC -std=c11 -I./abq -O1 -march=native -DSNOVA_OPT=$opt -DSNOVA_NAME=SNOVA_$name -DSNOVA_v=$v -DSNOVA_o=$o -DSNOVA_q=16 \
			-DSNOVA_l=$l -DSNOVA_r=$r -DSNOVA_m1=$m1 -o "$TMP/gen_abq" gen_abq.c $sym.c aes.c
		"$TMP/gen_abq" > "$OUT/abq_${target}_$lower.h"
	done
done
