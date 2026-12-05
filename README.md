# Running and testing the q-FFT

[qFFT.py](./qFFT.py) evaluates a linearized polynomial $f(X)=\sum_{i=0}^{n-1} a_i X^{q^i}$ at $n$ ordered tower-basis points in $\mathbb{F}_{q^m}$. The benchmark runs the recursive q-FFT and a direct evaluator on the same randomly generated coefficients.

## Set up the Python environment

The default benchmark and the eight-point example below were verified on 64-bit Windows with Python 3.12.11 and these package versions.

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

## Run a correctness check

Use the same interpreter to run the script. UTF-8 mode handles the Greek letters and check marks in its output.

```powershell
.\.venv\Scripts\python.exe -X utf8 -u .\qFFT.py
```

Python 3.12 may print an `invalid escape sequence` warning from a docstring. The tested script continued through verification.

The script runs one hardcoded case with $q=2$, $m=128$, and $r=7$. It generates $n=2^r=128$ evaluation points and samples 128 coefficients from $\mathbb{F}_{2^{128}}$ without setting a seed. The script defines no command-line options. To try other settings, use the Python interface below or edit the benchmark parameters in the script.

The script compares the two result lists in order using `zip`. It prints every mismatch and shows matching values only at indices 0 through 4. A run with no mismatches prints `All results verified correctly!`. The check has no separate length assertion. Mismatches and exceptions caught by the benchmark are reported in the output without an explicit nonzero exit status, so read the printed result when checking correctness.

## Compare evaluation times

The same run times each evaluation call once using `time.time()`, with the FFT first. Field construction, point generation, and coefficient generation take place before the timers start.

| Output | How to read it |
| --- | --- |
| `FFT time` | Elapsed seconds for one call to `evaluate(coeffs)`. |
| `Brute force time` | Elapsed seconds for one call to `brute_force_evaluate(coeffs)`. For each point $\alpha$ and coefficient $a_i$, it computes $a_i\alpha^{q^i}$ directly and sums the terms in the working field. |
| `Speedup` | Brute force time divided by FFT time. For example, `2.00x` means the FFT call took half as long in that run. |

There are no warm-ups, repeated trials, or CSV output. First-call overhead can affect the timings. Arithmetic in the working field `GF(2^128)` and repeated exponentiation may make the default run slow. In the verified run, all 128 evaluations matched. The eight-point example passed both assertions. Timings and speedup vary by run and machine.

## Evaluate your own polynomial

`LinearizedPolynomialFFT(q, m, r)` uses $q$ as the base field size, $m$ as the extension degree, and a nonnegative integer $r$ to set $n=2^r$. Use a positive integer $m$ with $n\le m$ and $n\mid m$. The constructor explicitly checks both conditions. The mathematical parameter $q$ is a prime power. The constructor delegates field construction to `galois` using `galois.primitive_poly(q, m)`. Compatibility with non-prime values of $q$ is unverified.

Supply coefficients in increasing order of $q$-degree as elements of `transform.F`. Pad unused coefficients with field zeros. `evaluate(coeffs)` requires exactly $n$ coefficients. `brute_force_evaluate(coeffs)` sums over the supplied coefficients and does not check their count. Both methods return values in the order of `transform.points`.

This example sets up $f(X)=X^2$ at eight points and checks the FFT result against the known formula and direct evaluation.

```python
from qFFT import LinearizedPolynomialFFT

transform = LinearizedPolynomialFFT(q=2, m=16, r=3)
F = transform.F
coeffs = [F(0), F(1)] + [F(0)] * (transform.n - 2)
values = transform.evaluate(coeffs)
assert values == [x * x for x in transform.points]
assert values == transform.brute_force_evaluate(coeffs)
```
