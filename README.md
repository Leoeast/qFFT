# Running and testing the q-FFT

[qFFT.py](./qFFT.py) evaluates a linearized polynomial $f(X)=\sum_{i=0}^{n-1} a_i X^{q^i}$ at $n$ ordered tower-basis points in $\mathbb{F}_{q^m}$. The benchmark runs the recursive q-FFT and a direct evaluator on the same randomly generated coefficients.

## Run a correctness check

From the directory containing `qFFT.py`, use Python 3 and install the `galois` package. With a virtual environment activated, run

```sh
python -m pip install galois
python qFFT.py
```

The script runs one hardcoded case with $q=2$, $m=128$, and $r=7$. It generates $n=2^r=128$ evaluation points and samples 128 coefficients from $\mathbb{F}_{2^{128}}$ without setting a seed. The script defines no command-line options. To try other settings, use the Python interface below or edit the benchmark parameters in the script.

The script compares the two result lists in order using `zip`. It prints every mismatch and shows matching values only at indices 0 through 4. A run with no mismatches prints `All results verified correctly!`. The check has no separate length assertion. Mismatches and exceptions caught by the benchmark are reported in the output without an explicit nonzero exit status, so read the printed result when checking correctness.

## Compare evaluation times

The same run times each evaluation call once using `time.time()`, with the FFT first. Field construction, point generation, and coefficient generation take place before the timers start.

| Output | How to read it |
| --- | --- |
| `FFT time` | Elapsed seconds for one call to `evaluate(coeffs)`. |
| `Brute force time` | Elapsed seconds for one call to `brute_force_evaluate(coeffs)`. For each point $\alpha$ and coefficient $a_i$, it computes $a_i\alpha^{q^i}$ directly and sums the terms in the working field. |
| `Speedup` | Brute force time divided by FFT time. For example, `2.00x` means the FFT call took half as long in that run. |

There are no warm-ups, repeated trials, or CSV output. First-call overhead can affect the timings. The $2^{128}$ -element working field and repeated exponentiation may make the default run slow. This README was checked against the source. The benchmark and the example below were not run, so runtime, speedup, and successful verification are unconfirmed.

## Evaluate your own polynomial

`LinearizedPolynomialFFT(q, m, r)` uses $q$ as the base field size, $m$ as the extension degree, and a nonnegative integer $r$ to set $n=2^r$. Use a positive integer $m$ with $n\le m$ and $n\mid m$. The constructor explicitly checks both conditions. The mathematical parameter $q$ is a prime power. The constructor delegates field construction to `galois` using `galois.primitive_poly(q, m)`. Compatibility with non-prime values of $q$ is unverified.

Pass elements of `transform.F` in order $[a_0, a_1, ...]$, where $a_i$ multiplies $X^{q^i}$. `evaluate(coeffs)` requires exactly $n=2^r$ entries. Use `transform.F(0)` for missing terms and to pad the list. `brute_force_evaluate(coeffs)` sums over the supplied coefficients and does not check their count. Both methods return values in the order of `transform.points`.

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
