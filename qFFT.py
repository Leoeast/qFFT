"""Forward q-FFT for linearized polynomials, with a pointwise timing comparison."""

import argparse
import csv
import random
import sys
from contextlib import ExitStack
from statistics import median
from time import perf_counter


class LinearizedPolynomialFFT:
    """Evaluate sum(a[i] * X**(q**i)) on the ordered quadratic-tower basis."""

    def __init__(self, q: int, m: int, r: int):
        import galois

        if q < 2 or not galois.is_prime_power(q):
            raise ValueError("q must be a prime power")
        if r < 0 or m < 1:
            raise ValueError("r must be nonnegative and m must be positive")
        self.q, self.m, self.r, self.n = q, m, r, 1 << r
        if m % self.n:
            raise ValueError(f"n={self.n} must divide m={m}")

        if m > 1 and galois.is_prime(q):
            # Keep the public implementation's field representation for prime q.
            modulus = galois.primitive_poly(q, m)
            self.F = galois.GF(q**m, irreducible_poly=modulus, repr='int')
        else:
            self.F = galois.GF(q**m, repr='int')
        self.lambdas = self._generate_lambdas()
        self.points = self._generate_points()

    def _generate_lambdas(self):
        # A generator of each subfield's multiplicative group lies outside
        # the preceding proper subfield. This requires no order factorization.
        primitive = self.F.primitive_element
        return [primitive ** ((self.F.order - 1) // (self.q ** (1 << level) - 1))
                for level in range(1, self.r + 1)]

    def _generate_points(self):
        # Appending the new half preserves the original mask ordering.
        points = [self.F(1)]
        for lam in self.lambdas:
            points.extend([lam * x for x in points])
        return points

    def _check_coeffs(self, coeffs):
        if len(coeffs) != self.n:
            raise ValueError(f"Expected {self.n} coefficients, received {len(coeffs)}")

    def evaluate(self, coeffs):
        """Evaluate the polynomial at all n points by the recursive q-FFT."""
        self._check_coeffs(coeffs)
        return self._fft(coeffs, self.lambdas, self.q, self.m)

    def _fft(self, coeffs, lambdas, q, m):
        if len(coeffs) == 1:
            return [coeffs[0]]
        inverse_frobenius = q ** (m - 1)
        odd_coeffs = [a ** inverse_frobenius for a in coeffs[1::2]]
        even = self._fft(coeffs[::2], lambdas[1:], q*q, m//2)
        odd = self._fft(odd_coeffs, lambdas[1:], q*q, m//2)

        lam = lambdas[0]
        lam_q = lam ** q
        result = []
        for u, v in zip(even, odd):
            twisted = v ** q
            result.append(u + twisted)
            result.append(lam * u + lam_q * twisted)
        return result

    def pointwise_evaluate(self, coeffs):
        """Direct evaluation using successive q-th powers (squaring when q=2)."""
        self._check_coeffs(coeffs)
        remaining = coeffs[1:]
        values = []
        for x in self.points:
            power = x
            total = coeffs[0] * power
            for a in remaining:
                power = power * power if self.q == 2 else power ** self.q
                total = total + a * power
            values.append(total)
        return values

    def brute_force_evaluate(self, coeffs):
        """Original independent-power reference, also usable on shorter inputs."""
        results = []
        for x in self.points:
            total = self.F(0)
            for i, coeff in enumerate(coeffs):
                total = total + coeff * (x ** (self.q ** i))
            results.append(total)
        return results


def _prepare_case(backend, q, m, n, seed):
    if backend == 'ntl':
        from qfft_native import NativeBenchmarkField
        case = NativeBenchmarkField(q, m, n, seed)
        return case.evaluate_fft, case.evaluate_pointwise

    transform = LinearizedPolynomialFFT(q, m, n.bit_length() - 1)
    rng = random.Random(seed)
    coeffs = [transform.F(rng.randrange(transform.F.order)) for _ in range(n)]
    return lambda: transform.evaluate(coeffs), lambda: transform.pointwise_evaluate(coeffs)


def _verify(outputs, n):
    fft, pointwise = outputs
    if len(fft) != n or len(pointwise) != n:
        raise RuntimeError(f"Expected {n} outputs from each evaluator")
    for index, (a, b) in enumerate(zip(fft, pointwise)):
        if a != b:
            raise RuntimeError(f"q-FFT and pointwise evaluation disagree at index {index} (n={n})")


def _benchmark(args, n, writer):
    m = n if args.m is None else args.m
    start = perf_counter()
    methods = _prepare_case(args.backend, args.q, m, n, args.seed)
    setup = perf_counter() - start
    samples = [[], []]
    for run in range(-args.warmups, args.repeats):
        outputs = [None, None]
        times = [0.0, 0.0]
        # Alternate the order so one method is not always timed first.
        for method in (run % 2, 1 - run % 2):
            start = perf_counter()
            outputs[method] = methods[method]()
            times[method] = perf_counter() - start
        _verify(outputs, n)
        del outputs
        if run >= 0:
            for sample, elapsed in zip(samples, times):
                sample.append(elapsed)
            if writer:
                _write_row(writer, args, n, m, run+1, setup, times)
    timings = [median(values) for values in samples]
    if writer:
        _write_row(writer, args, n, m, 'median', setup, timings)
    fft, direct = timings
    print(f"{n:>7} {m:>7} {setup:>10.6f} {fft:>12.6f} {direct:>13.6f} "
          f"{direct/fft:>9.2f}x {n:>7}/{n}", flush=True)


def _write_row(writer, args, n, m, trial, setup, times):
    fft, direct = times
    writer.writerow([args.backend, args.q, m, n, args.seed, args.warmups, trial,
                     f'{setup:.9f}', f'{fft:.9f}', f'{direct:.9f}', f'{direct/fft:.6f}', n])


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ['parallel']:
        try:
            from reviewer_benchmark.run import main as parallel_benchmark
        except ModuleNotFoundError as exc:
            raise SystemExit('The parallel benchmark needs the reviewer_benchmark directory '
                             'from the complete update package.') from exc
        return parallel_benchmark(argv[1:])
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog='On Apple M4, use "python qFFT.py parallel --help" for the archived '
               'eight-worker experiment.')
    parser.add_argument('--sizes', type=int, nargs='+', default=[128], metavar='N',
                        help='power-of-two transform lengths (default: 128)')
    parser.add_argument('--m', type=int, help='fixed extension degree (default: m=n for each size)')
    parser.add_argument('--q', type=int, default=2, help='base field order (default: 2)')
    parser.add_argument('--backend', choices=['galois','ntl'], default='galois')
    parser.add_argument('--repeats', type=int, default=3, help='timed repetitions (default: 3)')
    parser.add_argument('--warmups', type=int, default=1, help='untimed repetitions (default: 1)')
    parser.add_argument('--seed', type=int, default=1, help='coefficient seed (default: 1)')
    parser.add_argument('--csv', metavar='FILE', help='write individual trials and medians to FILE')
    args = parser.parse_args(argv)
    if args.repeats < 1 or args.warmups < 0:
        parser.error('repeats must be positive and warmups must be nonnegative')
    if not 0 <= args.seed < (1 << 64):
        parser.error('seed must be a nonnegative 64-bit integer')
    if any(n < 1 or n & (n-1) for n in args.sizes):
        parser.error('each transform length must be a positive power of two')
    if args.m is not None and (args.m < 1 or any(args.m % n for n in args.sizes)):
        parser.error('each transform length must divide m')
    if args.backend == 'ntl' and (args.q != 2 or (args.m is not None and args.m & (args.m-1))):
        parser.error('the binary NTL backend requires q=2 and power-of-two m')
    try:
        with ExitStack() as stack:
            writer = None
            if args.csv:
                handle = stack.enter_context(open(args.csv, 'w', newline='', encoding='utf-8'))
                writer = csv.writer(handle)
                writer.writerow(['backend','q','m','n','seed','warmups','trial','setup_s',
                                 'qfft_s','pointwise_s','speedup','verified_points'])
            print(f'backend={args.backend}  q={args.q}  seed={args.seed}  '
                  f'warmups={args.warmups}  repeats={args.repeats}  times in seconds (median)')
            print(f'{"n":>7} {"m":>7} {"setup":>10} {"q-FFT":>12} {"pointwise":>13} '
                  f'{"speedup":>10} {"verified":>12}', flush=True)
            for n in args.sizes:
                _benchmark(args, n, writer)
                if writer:
                    handle.flush()
    except (ValueError, OSError, ImportError, RuntimeError) as exc:
        parser.exit(1, f'qFFT: {exc}\n')


if __name__ == '__main__':
    main()
