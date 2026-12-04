# Running and testing the q-FFT

[`qFFT.py`](./qFFT.py) evaluates a linearized polynomial $f(X)=\sum_{i=0}^{n-1} a_i X^{q^i}$ at $n$ ordered tower-basis points in $\mathbb{F}_{q^m}$. The benchmark runs the recursive q-FFT and a pointwise evaluator on the same coefficients and points. For $q=2$, the pointwise algorithm obtains $x,x^2,x^4,\ldots$ by successive squaring.

## Run a correctness check

From the directory containing the timing-enabled `qFFT.py`, run the following commands on macOS or Linux. The default backend uses Python and the `galois` package.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install "galois==0.4.12"
python qFFT.py --sizes 8 --m 16 --warmups 0 --repeats 1
```

The last column should read **`8/8`**. The script compares every output in order and exits with an error at the first mismatch. Use this small run to check the installation. The timing example below includes a warm-up before measurements.

## Compare evaluation times

```sh
python qFFT.py --sizes 8 16 32 --m 32 --warmups 1 --repeats 3 --seed 1 --csv timings.csv
```

This compares three transform lengths in the same field, $\mathbb F_{2^{32}}$. Each $n$ must be a positive power of two dividing $m$. Omit `--m` to use $m=n$ for each row. The script alternates the order of the two methods and checks their outputs after every warm-up and measured trial.

| Output | How to read it |
| --- | --- |
| `setup` | Seconds spent preparing the field, evaluation points and coefficients, measured once per size. |
| `q-FFT`, `pointwise` | Median elapsed seconds per full evaluation across timed trials. Each timer covers only the evaluation call. |
| `speedup` | Pointwise median divided by q-FFT median. For example, `2.00x` means the q-FFT took half as long. |
| `verified` | Number of matching evaluations out of $n$. The final row of this example should show `32/32`. |

`timings.csv` contains one row per measured trial and one median row per size. When reporting results, record the backend, hardware, Python version, field parameters, seed, warm-ups and repetition count. Run `python qFFT.py --help` for all timing options.

## Evaluate your own polynomial

The Python interface accepts coefficients in increasing order of $q$-degree. Supply exactly $n=2^r$ field elements, padding unused coefficients with field zeros. This example evaluates $f(X)=X^2$ at eight points and checks the result against both the known formula and the pointwise evaluator.

```python
from qFFT import LinearizedPolynomialFFT

transform = LinearizedPolynomialFFT(q=2, m=16, r=3)
F = transform.F
coeffs = [F(0), F(1)] + [F(0)] * (transform.n - 2)
values = transform.evaluate(coeffs)
assert values == [x * x for x in transform.points]
assert values == transform.pointwise_evaluate(coeffs)
```
