# SNOVA in SageMath

This directory contains the SageMath script `snova.sage`, which implements SNOVA and can generate valid KAT files. The script supports the SNOVA variant with rectangular signatures introduced in Round 3.

The directory also contains `mayo_snova.sage`, which implements an alternative representation of the SNOVA public map. It can generate valid Round 2 SNOVA KAT files as well as the Round 2 MAYO-1 KAT files. This script demonstrates that MAYO can be viewed as an instance of SNOVA with $l=1$. By default it uses the Round 2 SNOVA parameter set (24, 5, 16, 4); to generate the MAYO-1 KAT, change `if True:` to `if False:` in the parameter section at the top of the script.

The file `snova.pdf` contains a description of the algorithms in `snova.sage`. It was generated from the script by Claude Code and has not been checked by the SNOVA team. The official specification is in [`Supporting_Documentation`](../Supporting_Documentation).

## Usage

The scripts use the NIST DRBG in the `nistrng` package of this directory. Run them from this directory, with `PYTHONPATH` set to it:

```bash
cd sage
export PYTHONPATH=`pwd`
sage snova.sage
```

`snova.sage` takes two optional arguments: the name of a parameter set, such as `SNOVA_I_S` or, for the public key expansion with AES, `SNOVA_I_S_AES`, and the number of KAT entries to print. Without arguments, it prints the first KAT entry of SNOVA_I_S with SHAKE:

```bash
sage snova.sage SNOVA_III_B_AES 100
```

The `sagekat.py` script runs `snova.sage` with 100 KAT entries for all recommended SNOVA parameter sets, with SHAKE and AES, and prints the SHAKE256 digest of each output. Compare these digests with the `.rsp` digests in [`dist/KATs`](../dist/KATs) to check that the SageMath and C implementations agree. Add `multi` to run the parameter sets in parallel:

```bash
python3 sagekat.py
python3 sagekat.py multi
```

`snova.py` is a port of `snova.sage` to plain Python, using numpy and galois instead of SageMath. It takes the same arguments as `snova.sage`:

```bash
pip install numpy galois
python3 snova.py                  # first KAT entry of SNOVA_I_S
python3 snova.py SNOVA_I_S_AES 100
```

The files `SNOVA_27_5_16_4`, `R2_SNOVA_24_5_16_4` and `R2_MAYO_1_KAT` contain example output of the scripts: the first KAT entry of SNOVA_I_S, of the Round 2 parameter set (24, 5, 16, 4), and of Round 2 MAYO-1. The first line, which starts with `#`, differs from the current output of the scripts, which also lists the parameters; the KAT entries are identical.
