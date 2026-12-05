# Running and testing the q-FFT

[qFFT.py](./qFFT.py) evaluates a linearized polynomial at ordered tower-basis points in `$GF(q^m)$`. The benchmark compares an iterative q-FFT and direct evaluation on the same polynomial.

## Set up the Python environment

The small correctness checks for this script were run on 64-bit Windows with Python 3.12.11 and these package versions.

| Package | Tested version |
| --- | --- |
| `galois` | `0.4.11` |
| `numpy` | `2.2.6` |
| `numba` | `0.61.2` |
| `llvmlite` | `0.44.0` |
| `typing_extensions` | `4.14.1` |

Open PowerShell in the directory containing `qFFT.py`. Check that `python --version` reports Python 3.12.11 to reproduce the tested setup. If another version appears, use the full path to your Python 3.12.11 executable in the `-m venv` command.

```powershell
python --version
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install "galois==0.4.11" "numpy==2.2.6" "numba==0.61.2" "llvmlite==0.44.0" "typing_extensions==4.14.1"
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe -c "import numpy, galois; print(numpy.__version__, galois.__version__)"
```

The last command should print `2.2.6 0.4.11`. If you run from an editor, select `.venv\Scripts\python.exe` as its Python interpreter. On the machine used for testing, the default Python 3.12 environment failed during `import galois` because it loaded NumPy 1.21.6. Running with the virtual environment's interpreter resolved that error.

The installation command needs access to a package index or a local wheel directory. If pip reports a proxy or connection error before "No matching distribution found", check the connection or package index first. After installation, confirm that both the dependency check and the import command succeed before running the benchmark.

## Run the default benchmark

From the directory containing `qFFT.py`, use the virtual environment created above.

```powershell
.\.venv\Scripts\python.exe -X utf8 -u .\qFFT.py
```

The benchmark uses `q=2`, `m=1024`, `r=10`, and `n=1024`, with random coefficients generated using seed 1. The script has no command-line options. To run another benchmark, edit `q, m, r` in the main block or use the Python interface below.

The script reports timings for the primitive polynomial search, field construction, lambda generation, and point generation. The 1024-point case may take time, including before the evaluation timers start. A successful run prints `All 1024 results verified correctly!`. A mismatch raises `RuntimeError`. The current default benchmark was reviewed against the source. It was not timed for this README.

## Compare evaluation times

| Output | How to read it |
| --- | --- |
| `FFT time` | One call to `evaluate(coeffs)`, including the first build of the FFT lookup tables. A later call on the same transform can reuse them. |
| `Optimized direct time` | One call to `direct_evaluate(coeffs)`, including its own table construction. |
| `Speedup` | Optimized direct evaluation time divided by FFT time. A value above `1.00x` indicates a faster FFT in that run. |

Common field, point, and coefficient setup are outside both evaluation timers. The benchmark runs the FFT first and measures each method once. First-call overhead and run-to-run variation can affect the ratio.

For `q=2`, the FFT uses byte lookup tables and XOR for fixed Frobenius powers and multiplication by the fixed factors at each level. The direct evaluator computes successive powers by squaring and builds a multiplication table for each nonzero coefficient, reusing that table across points. It still sums terms point by point. `brute_force_evaluate(coeffs)` is available as a reference using ordinary `galois` arithmetic and successive powers.

With odd prime values of `q`, the FFT uses the general iterative path and `direct_evaluate(coeffs)` calls `brute_force_evaluate(coeffs)`. The binary lookup-table path applies to `q=2`.


