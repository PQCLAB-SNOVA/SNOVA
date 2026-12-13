#!/bin/sh
# SPDX-License-Identifier: MIT
#
# Run the MSan constant time test, see ct_msan.c, for all of the recommended parameter sets
#
# Usage: sh ct_msan.sh [OPT ...]
#
# The default is to test all implementations that should be constant time on this architecture. The logs are stored in
# build_ct_msan. Set JOBS to change the number of parallel jobs, and CT_CC or ARCH to select the compiler and the architecture.

if [ "$1" = "--run" ]; then
	# Internal, run a single test
	opt=$2; name=$3; v=$4; o=$5; l=$6; r=$7; m1=$8; aes=$9
	dir=build_ct_msan/${opt}_$name
	mkdir -p "$dir" && cp -r ./*.c ./*.h abq ct_msan.sed Makefile "$dir" || exit 1
	params="-D SNOVA_v=$v -D SNOVA_o=$o -D SNOVA_q=16 -D SNOVA_l=$l -D SNOVA_r=$r -D SNOVA_m1=$m1 -D SNOVA_NAME=$name"
	if [ "$aes" = 1 ]; then
		params="$params -D AESCTR"
	fi
	if make -C "$dir" ct_msan OPT="$opt" ARCH="${ARCH:-native}" CT_CC="${CT_CC:-clang}" P="$params" > "$dir.log" 2>&1; then
		echo "PASS $opt $name"
	else
		echo "FAIL $opt $name, see $dir.log"
		res=1
	fi
	rm -rf "$dir"
	exit ${res:-0}
fi

cd "$(dirname "$0")" || exit 1
rm -rf build_ct_msan

case "$(${CT_CC:-clang} -dumpmachine 2>/dev/null)" in
aarch64* | arm64*) default="OPT NEON MEM TINYMEM" ;;
*) default="OPT AVX2 GFNI MEM TINYMEM" ;;
esac

for opt in ${*:-$default}; do
	while read -r name params; do
		echo "$opt $name $params 0"
		echo "$opt ${name}_AES $params 1"
	done <<-END
		SNOVA_I_K 29 3 4 8 5
		SNOVA_I_B 27 4 4 6 5
		SNOVA_I_S 27 5 4 4 5
		SNOVA_III_K 38 4 4 8 7
		SNOVA_III_B 38 5 4 6 7
		SNOVA_III_S 38 6 4 5 7
		SNOVA_V_K 40 4 5 8 6
		SNOVA_V_B 40 5 5 6 6
		SNOVA_V_S 40 6 5 5 6
	END
done | xargs -P "${JOBS:-$(nproc)}" -L 1 sh ./ct_msan.sh --run

# xargs returns non-zero if any of the tests failed
if [ $? -ne 0 ]; then
	echo "FAIL"
	exit 1
fi
echo "All tests passed"
