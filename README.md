# Secant defectiveness in bidegree (2,2)

This repository contains the verification script for Section 8 of Rick Rischter's *On secant defectiveness of Segre-Veronese varieties of bidegree (2,2): A complete classification*.

## Reproduce the computations

From the repository root, run these commands in a Python 3 environment.

```sh
python3 -m pip install python-flint==0.9.0
python3 SV22_verify.py
```

Tested with Python 3.12.16 and python-flint 0.9.0. Run Python with assertions enabled (the default). No input files or random seeds are required.

The script checks the induction for the 2,211 pairs with 4 ≤ a ≤ b ≤ 69. It then constructs the interpolation matrices from the deterministic point coordinates in the paper and computes 18 exact ranks over the field of 101 elements.

| Part of the proof | Rank computations |
| --- | ---: |
| Proposition 8.1, initial cases with a = 3 | 9 |
| Proposition 8.2, remaining direct checks in the finite triangle | 4 |
| Proposition 8.3, bounds for the exceptional formats | 5 |

For each matrix the output gives the dimensions a and b, the secant order h, the matrix size, the required rank and the computed rank. A successful run ends with

```text
OK: 2211 pairs and 18 ranks verified.
```
