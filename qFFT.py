"""
Please ensure the galois library is installed before running:
pip install galois
"""

import galois
import random
import time
import math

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
        
        # Check divisibility condition
        if self.n > m:
            raise ValueError(f"n={self.n} must not be greater than m={m}")
        if m % self.n != 0:
            raise ValueError(f"m={m} must be divisible by n={self.n}")
        
        # Construct the working field
        print(f"Constructing working field GF({q}^{m})...")
        if m >= 128 and q == 2:
            self.F = galois.GF(q**m, irreducible_poly=galois.primitive_poly(q, m), repr='int')
        else:
            self.F = galois.GF(q**m, repr='int')

        print(f"Working field F_{{q^{m}}} constructed, size: {self.F.order}")
        
        # Generate λ list
        print("Generating λ list...")
        self.lambdas = self._generate_lambdas()
        
        # Generate evaluation point set
        print("Generating evaluation point set...")
        self.points = self._generate_points()
        
        print(f"Initialization complete, n={self.n}, r={self.r}")

    def _generate_lambdas(self):
        """
        Generate λ elements satisfying λ_l ∈ F_{q^{2^l}} \ F_{q^{2^{l-1}}}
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
            print(f"  λ_{l} generated successfully, order: {generator.multiplicative_order()}")
        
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
        
        # Recursive FFT call
        return self._fft(coeffs, self.lambdas, self.q, self.m)

    def _fft(self, coeffs, lambdas, q, m):
        """
        Recursive FFT algorithm
        coeffs: Coefficient list for the current layer
        lambdas: List of λ values to be used from this layer onward
        q: Current field's q
        m: Current field's exponent
        """
        n = len(coeffs)
        
        if n == 1:
            return [coeffs[0]]
        
        half = n // 2
        lam = lambdas[0]  # Current layer's λ
        
        # Split coefficients
        f_even = coeffs[0::2]   # Even indices: f_0, f_2, f_4, ...
        f_odd = coeffs[1::2]    # Odd indices: f_1, f_3, f_5, ...
        
        # Transform the odd part: f_odd[i] becomes f_odd[i]^{q^{m-1}}
        f_odd_transformed = [c ** (q ** (m - 1)) for c in f_odd]
        
        # Recursive calls (note: the next layer's field is F_{q^2}^{m/2})
        # According to the paper, q becomes q^2, m becomes m/2
        y_even = self._fft(f_even, lambdas[1:], q**2, m//2)
        y_odd = self._fft(f_odd_transformed, lambdas[1:], q**2, m//2)
        
        # Combine results
        result = []
        lam_q = lam ** q
        
        for i in range(half):
            # According to the paper's formula
            result.append(y_even[i] + (y_odd[i] ** q))
            result.append(lam * y_even[i] + lam_q * (y_odd[i] ** q))
        
        return result

    def brute_force_evaluate(self, coeffs):
        """
        Brute force evaluation for verification
        """
        results = []
        for alpha in self.points:
            value = self.F(0)
            for i, coeff in enumerate(coeffs):
                value += coeff * (alpha ** (self.q ** i))
            results.append(value)
        return results


# ------------------- Test Code -------------------
if __name__ == "__main__":
    # Test case
    print("="*60)
    print("Test Case 1: q=2, m=128, r=7 (n=128)")
    print("="*60)
    
    q, m, r = 2, 128, 7
    try:
        fft_tool = LinearizedPolynomialFFT(q, m, r)
        print(f"Evaluation point set: {fft_tool.points}")
        print(f"λ list (λ_1,...,λ_{r}): {fft_tool.lambdas}")
        
        # Randomly generate polynomial coefficients
        n = fft_tool.n
        coeffs = [fft_tool.F.Random() for _ in range(n)]
        print(f"\nOriginal coefficients: {coeffs}")
        
        # FFT evaluation
        import time
        start = time.time()
        evals_fft = fft_tool.evaluate(coeffs)
        fft_time = time.time() - start
        
        # Brute force evaluation
        start = time.time()
        evals_brute = fft_tool.brute_force_evaluate(coeffs)
        brute_time = time.time() - start
        
        print(f"\nFFT time: {fft_time:.6f}s")
        print(f"Brute force time: {brute_time:.6f}s")
        print(f"Speedup: {brute_time/fft_time:.2f}x")
        
        # Verify results
        print("\nVerification results:")
        all_correct = True
        for i, (fft_val, brute_val) in enumerate(zip(evals_fft, evals_brute)):
            if fft_val != brute_val:
                print(f"  Point {i}: FFT={fft_val}, Brute={brute_val} ❌")
                all_correct = False
            elif i < 5:  # Print only first 5
                print(f"  Point {i}: {fft_val} ✅")
        
        if all_correct:
            print("\n✅ All results verified correctly!")
        else:
            print("\n❌ Errors found in results")
            
    except Exception as e:
        print(f"Error: {e}")
        import traceback
        traceback.print_exc()
