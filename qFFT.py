"""
Please ensure the galois library is installed before running:
pip install galois
"""

import galois
import time

class _BinaryLinearMap:
    """Apply a GF(2)-linear map using the images of polynomial-basis bits."""

    def __init__(self, images):
        self.images = tuple(images)
        tables = []
        for start in range(0, len(self.images), 8):
            table = [0]
            for image in self.images[start:start + 8]:
                table += [value ^ image for value in table]
            tables.append(table)
        self.tables = tuple(tables)

    def apply(self, value):
        result = 0
        for table in self.tables:
            result ^= table[value & 255]
            value >>= 8
        return result

    def compose_with_self(self):
        return _BinaryLinearMap(self.apply(image) for image in self.images)


class LinearizedPolynomialFFT:
    """
    Implements FFT for q-linear polynomials based on the recursive divide-and-conquer algorithm from Section 5 of the paper.
    Requires n = 2^r and n | m.
    """

    def __init__(self, q: int, m: int, r: int):
        """
        Parameters:
            q: Prime power, base field size.
            m: Extension field exponent, F_{q^m} is the working field.
            r: Satisfies 2^r = n, with n dividing m.
        """
        self.q = q
        self.m = m
        self.r = r
        self.n = 1 << r                     # 2^r
        self._binary_levels = None
        
        # Check divisibility condition
        if self.n > m:
            raise ValueError(f"n={self.n} must not be greater than m={m}")
        if m % self.n != 0:
            raise ValueError(f"m={m} must be divisible by n={self.n}")
        
        # Construct the working field
        print(f"Constructing working field GF({q}^{m})...")
        
        started = time.perf_counter()
        if m == 1:
            self.F = galois.GF(q, repr='int')
        else:
            polynomial = galois.primitive_poly(q, m)
            print(f"Primitive polynomial: {time.perf_counter() - started:.3f}s")
            started = time.perf_counter()
            self.F = galois.GF(q**m, irreducible_poly=polynomial, repr='int')
        print(f"Field construction: {time.perf_counter() - started:.3f}s")
      

        print(f"Working field F_{{q^{m}}} constructed, size: {self.F.order}")
        
        self._binary_modulus = int(self.F.irreducible_poly) if q == 2 else None

        # Generate λ list
        print("Generating λ list...")
        started = time.perf_counter()
        self.lambdas = self._generate_lambdas()
        print(f"Lambda generation: {time.perf_counter() - started:.3f}s")
        
        # Generate evaluation point set
        print("Generating evaluation point set...")
        started = time.perf_counter()
        self.points = self._generate_points()
        print(f"Point generation: {time.perf_counter() - started:.3f}s")
        
        print(f"Initialization complete, n={self.n}, r={self.r}")

    def _generate_lambdas(self):
        """
        Generate each λ in its tower field and outside the previous subfield.
        """
        lambdas = []
        
        for l in range(1, self.r + 1):
            exp = 1 << l           # 2^l
            sub_exp = 1 << (l-1)   # 2^{l-1}
            
            # Check subfield condition
            if self.m % exp != 0:
                raise ValueError(f"m={self.m} must be divisible by 2^{l}={exp}")
            
            # Compute q^{2^l} and q^{2^{l-1}}
            q_exp = self.q ** exp
            q_sub_exp = self.q ** sub_exp
            
            # Obtain primitive element of the working field
            primitive = self.F.primitive_element
            
            # Compute generator of F_{q^{2^l}}
            exponent = (self.F.order - 1) // (q_exp - 1)
            generator = primitive ** exponent
            
            # Ensure generator is not in F_{q^{2^{l-1}}}
            while generator ** q_sub_exp == generator:
                # Square to step out of the subfield
                generator = generator ** 2
            
            lambdas.append(generator)
            # A primitive element raised to this exponent has order q_exp - 1.
            print(f"  λ_{l} generated successfully, order: {q_exp - 1}")
        
        return lambdas  # Order: λ_1, λ_2, ..., λ_r

    def _generate_points(self):
        """
        Generate evaluation point set A_r = { λ_1^{e_1} λ_2^{e_2} ... λ_r^{e_r} | e_i ∈ {0,1} }
        """
        points = []
        for idx in range(self.n):
            prod = self.F(1)
            # Binary representation of idx determines whether each λ is selected
            for i in range(self.r):
                if (idx >> i) & 1:
                    prod *= self.lambdas[i]  # lambdas order is λ_1, λ_2, ..., λ_r
            points.append(prod)
        return points

    def evaluate(self, coeffs):
        """
        Multi-point evaluation: evaluate the q-linear polynomial F(x) = Σ f_i x^{q^i} on the point set A_r.
        """
        if len(coeffs) != self.n:
            raise ValueError(f"Number of coefficients should be {self.n}")
        
        if self.q == 2 and self.r > 0:
            return self._fft_binary(coeffs)
        return self._fft_iterative(coeffs)

    def _binary_times_x(self, value):
        shifted = value << 1
        if shifted >> self.m:
            return shifted ^ self._binary_modulus
        return shifted

    def _binary_multiplication_map(self, constant):
        # The images are constant * x**i, reduced modulo the field polynomial.
        images = []
        for _ in range(self.m):
            images.append(constant)
            constant = self._binary_times_x(constant)
        return _BinaryLinearMap(images)

    def _binary_square_map(self):
        images = []
        image = 1
        for _ in range(self.m):
            images.append(image)
            image = self._binary_times_x(self._binary_times_x(image))
        return _BinaryLinearMap(images)

    def _build_binary_levels(self):
        forward = self._binary_square_map()

        # The inverse of squaring maps x to x**(2**(m-1)).
        root_x = 2
        for _ in range(self.m - 1):
            root_x = forward.apply(root_x)
        inverse_images = []
        even_image, odd_image = 1, root_x
        for _ in range(self.m // 2):
            inverse_images.extend((even_image, odd_image))
            even_image, odd_image = self._binary_times_x(even_image), self._binary_times_x(odd_image)
        inverse = _BinaryLinearMap(inverse_images)

        levels = []
        for index, lam in enumerate(self.lambdas):
            lam = int(lam)
            levels.append((
                forward,
                inverse,
                self._binary_multiplication_map(lam),
                self._binary_multiplication_map(forward.apply(lam)),
            ))
            if index + 1 < self.r:
                # The Frobenius exponent doubles at each FFT level.
                forward = forward.compose_with_self()
                inverse = inverse.compose_with_self()
        return tuple(levels)

    def _fft_binary(self, coeffs):
        if self._binary_levels is None:
            self._binary_levels = self._build_binary_levels()

        blocks = [[int(coeff) for coeff in coeffs]]
        for _, inverse, _, _ in self._binary_levels:
            children = []
            for block in blocks:
                children.append(block[0::2])
                children.append([inverse.apply(c) for c in block[1::2]])
            blocks = children

        for forward, _, mul_lam, mul_lam_q in reversed(self._binary_levels):
            parents = []
            for even, odd in zip(blocks[0::2], blocks[1::2]):
                merged = []
                for even_value, odd_value in zip(even, odd):
                    odd_q = forward.apply(odd_value)
                    merged.append(even_value ^ odd_q)
                    merged.append(mul_lam.apply(even_value) ^ mul_lam_q.apply(odd_q))
                parents.append(merged)
            blocks = parents
        return list(self.F(blocks[0]))

    def _fft_iterative(self, coeffs):
        blocks = [coeffs]
        levels = []
        q, m = self.q, self.m
        for lam in self.lambdas:
            levels.append((q, lam))
            inverse_exponent = q ** (m - 1)
            children = []
            for block in blocks:
                children.append(block[0::2])
                children.append([c ** inverse_exponent for c in block[1::2]])
            blocks = children
            q, m = q ** 2, m // 2

        for q, lam in reversed(levels):
            lam_q = lam ** q
            parents = []
            for even, odd in zip(blocks[0::2], blocks[1::2]):
                merged = []
                for even_value, odd_value in zip(even, odd):
                    odd_q = odd_value ** q
                    merged.append(even_value + odd_q)
                    merged.append(lam * even_value + lam_q * odd_q)
                parents.append(merged)
            blocks = parents
        return blocks[0]

    def direct_evaluate(self, coeffs):
        """Evaluate the polynomial term by term using binary-field tables."""
        if self.q != 2:
            return self.brute_force_evaluate(coeffs)

        coeffs = [int(coeff) for coeff in coeffs]
        square = self._binary_square_map().apply
        powers = [int(point) for point in self.points]
        values = [0] * len(powers)
        for index, coeff in enumerate(coeffs):
            if index:
                powers = [square(power) for power in powers]
            if coeff:
                multiply = self._binary_multiplication_map(coeff).apply
                values = [value ^ multiply(power) for value, power in zip(values, powers)]
        return list(self.F(values))

    def brute_force_evaluate(self, coeffs):
        """Evaluate directly, reusing successive q-th powers at each point."""
        results = []
        for alpha in self.points:
            value = self.F(0)
            power = alpha
            for i, coeff in enumerate(coeffs):
                if i > 0:
                    power = power ** self.q
                value += coeff * power
            results.append(value)
        return results


if __name__ == "__main__":
    q, m, r = 2, 1024, 10
    print(f"Test case: q={q}, m={m}, r={r} (n={1 << r})")
    fft_tool = LinearizedPolynomialFFT(q, m, r)
    coeffs = list(fft_tool.F.Random(fft_tool.n, seed=1))

    print("Running FFT (including FFT-specific precomputation)...")
    start = time.perf_counter()
    evals_fft = fft_tool.evaluate(coeffs)
    fft_time = time.perf_counter() - start
    print(f"FFT time: {fft_time:.6f}s")

    print("Running optimized direct evaluation (including direct-specific precomputation)...")
    start = time.perf_counter()
    evals_brute = fft_tool.direct_evaluate(coeffs)
    brute_time = time.perf_counter() - start
    print(f"Optimized direct time: {brute_time:.6f}s")
    print(f"Speedup: {brute_time / fft_time:.2f}x")

    if evals_fft != evals_brute:
        raise RuntimeError("FFT and direct evaluation returned different results.")
    print(f"All {len(evals_fft)} results verified correctly!")
