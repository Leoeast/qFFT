# Running and testing the q-FFT

[qFFT.py](./qFFT.py) evaluates a linearized polynomial at ordered tower-basis points in $`GF(q**m)`$. The benchmark compares an iterative q-FFT and direct evaluation on the same polynomial.

## Set up the Python environment

You can run code with these packages.

| Package | Tested version |
| --- | --- |
| `galois` | `0.4.11` |
| `numpy` | `2.2.6` |
| `numba` | `0.61.2` |
| `llvmlite` | `0.44.0` |
| `typing_extensions` | `4.14.1` |

## Run the default benchmark

From the directory containing `qFFT.py`, use the virtual environment created above.

```powershell
python.exe  qFFT.py
```

The benchmark uses `q=2`, `m=1024`, `r=10`, and `n=1024`, with random coefficients generated using seed 1. The script has no command-line options. To run another benchmark, edit `q, m, r` in the main block.

A successful run prints `All 1024 results verified correctly!`. A mismatch raises `RuntimeError`.

## Compare evaluation times

| Output | How to read it |
| --- | --- |
| `FFT time` | One call to `evaluate(coeffs)`, including the first build of the FFT lookup tables. A later call on the same transform can reuse them. |
| `direct time` | One call to `direct_evaluate(coeffs)`, including its own table construction. |
| `Speedup` | Optimized direct evaluation time divided by FFT time. A value above `1.00x` indicates a faster FFT in that run. |

