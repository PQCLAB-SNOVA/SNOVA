# Prepare the sources for the MSan constant time test, see ct_msan.h. Line numbers do not change.

# Replace the barriers, as MSan does not support inline assembly
s/__asm__\("" : "\+[rxw]"\((\w+)\)\)/CT_MSAN_BARRIER(\1)/

# Clearing registers has no effect on the test
s/__asm__ __volatile__\("vpxord .*\);/(void)0;/
s/__asm__ __volatile__\("movi .*\);/(void)0;/

# Keeping a stack frame allocated has no effect on the test
s/__asm__ __volatile__\("" : : "r"\(x\) : "memory"\)/((void)(x))/

# MSan ignores carries, for example it considers (secret + 15) >> 4 to be public for a 4-bit secret. The constant time helper
# functions depend on carries. Mark all bits of the arguments as secret if any of the bits is secret.
s/\bct_\w+\(uint[0-9]+_t (\w+)\) \{/& CT_MSAN_BARRIER(\1);/
s/\bct_\w+\(uint[0-9]+_t (\w+), uint[0-9]+_t (\w+)\) \{/& CT_MSAN_BARRIER(\1); CT_MSAN_BARRIER(\2);/
