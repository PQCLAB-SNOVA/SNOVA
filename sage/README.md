# SNOVA in SageMath

This directory contains the SageMath script `snova.sage`, which implements SNOVA and can generate valid KAT files. The script supports the SNOVA variant with rectangular signatures introduced in Round 3.

The directory also contains `mayo_snova.sage`, which implements an alternative representation of the SNOVA public map. It can generate valid Round 2 SNOVA KAT files as well as the Round 2 MAYO-1 KAT files. This script demonstrates that MAYO can be viewed as an instance of SNOVA with $l=1$.

## Usage

The scripts use the NIST DRBG in the `nistrng` package of this directory. Run them from this directory, with `PYTHONPATH` set to it:

```bash
cd sage
export PYTHONPATH=`pwd`
sage snova.sage
```

`snova.sage` prints the first KAT entry for the parameters set at the top of the script, by default SNOVA_I_S with SHAKE.

The `sagekat.py` script runs `snova.sage` with 100 KAT entries for all recommended SNOVA parameter sets, with SHAKE and AES, and prints the SHAKE256 digest of each output. Compare these digests with the `.rsp` digests in [`dist/KATs`](../dist/KATs) to check that the SageMath and C implementations agree. Add `multi` to run the parameter sets in parallel:

```bash
python3 sagekat.py
python3 sagekat.py multi
```

The files `SNOVA_27_5_16_4`, `R2_SNOVA_24_5_16_4` and `R2_MAYO_1_KAT` contain example output of the scripts: the first KAT entry of SNOVA_I_S, of the Round 2 parameter set (24, 5, 16, 4), and of Round 2 MAYO-1.
