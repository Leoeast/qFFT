# Concrete performance comparison of polynomial commitment schemes

The table compares one evaluation opening for FGI-PCS, the rank-metric Ligero-style PCS of [21], and direct binary additive RS-FRI. All three open the same polynomial $f(X)=\sum_{i=0}^{k-1}a_iX^{2^i}$, where $k=2^{14}$ and $a_i\in\mathbb F_{2^{65536}}$. Its coefficients occupy **128 MiB**. We use code rate $1/4$ and a cached commitment. Rank Ligero’s initial commitment test has already been performed. Proof sizes count transmitted bytes. CPU times are single-worker estimates derived from measured primitive costs.

| Interactive target | Scheme | Queries | Opening proof size | Verifier CPU | Opening prover CPU |
| ---: | --- | ---: | ---: | ---: | ---: |
| 100 bits | FGI | 150 paths | **10.82 MiB** | **32.42 s** | 458.35 s |
| 100 bits | Rank Ligero [21] | 125 rows | 126.04 MiB | 43.85 s | **27.79 s** |
| 100 bits | Direct binary RS-FRI | 149 paths | 614.65 GiB | 3.18 h | Infeasible at this domain size |
| 128 bits | FGI | 191 paths | **13.49 MiB** | **36.91 s** | 458.35 s |
| 128 bits | Rank Ligero [21] | 152 rows | 153.05 MiB | 50.91 s | **27.79 s** |
| 128 bits | Direct binary RS-FRI | 191 paths | 787.91 GiB | 4.06 h | Infeasible at this domain size |

Relative to rank Ligero, FGI saves **91.41%** of the opening bytes at 100 bits and **91.19%** at 128 bits. The projected verifier CPU savings are **26.1%** and **27.5%**, respectively. At 128 bits, FGI sends eight field elements per path, while rank Ligero sends 128 per row. FGI still checks seven folds per path. Across 191 paths, its 24,257 binary square roots account for **16.82 s** of verification. Rank Ligero has the faster opening prover at both targets. The direct RS-FRI figures apply to this polynomial’s maximum ordinary degree.

## How to check the estimates

For $F$ transmitted field elements and $H$ SHA-256 digests, the opening occupies $8192F+32H$ bytes. One MiB is $2^{20}$ bytes and one GiB is $2^{30}$ bytes. Opening sizes include the claimed value and share authentication data within each queried pair or row. Each query is authenticated separately. We allocate half of each interactive error budget to sampling. The query counts below use the stated detection bounds for each construction.

- **FGI.** For $n=m=2^{16}$, set $e=\lfloor(n-k-\kappa-6)/2\rfloor$ and $\delta=e/n$. This gives $e=24{,}523$ and $24{,}509$. Assuming at least a $\delta$ chance of detecting an inconsistency per path outside exceptional challenges, take the least $\ell$ with $(1-\delta)^\ell\le 2^{-(\kappa+1)}$. Seven folds leave 128 terminal coefficients. At 128 bits, $136+8\ell=1{,}664$ elements and $7+84\ell=16{,}051$ digests give **14,145,120 bytes**, or **13.49 MiB**.
- **Rank Ligero [21].** Each queried row contains 128 elements, or **1 MiB**. If at least 192 of 512 rows reveal an error, sampling $t$ distinct rows misses them with probability at most $\binom{320}{t}/\binom{512}{t}$. Choosing the least $t$ that meets the sampling budget gives 125 and 152 rows. Including the response vector, the opening carries $129+128t$ elements and $9t$ digests. [Construction, §4.2](https://arxiv.org/html/2609.09838v2#S4.SS2)
- **Direct RS-FRI.** The ordinary degree can reach $K=2^{16383}$. Opening at a point outside the domain uses a quotient of degree less than $K$. At rate $1/4$, the domain has $N=4K=2^{16385}$ positions. Binary folding to 512 positions takes 16,376 rounds. We use the unique-decoding regime for a single evaluation and choose the least $s$ with $(5/8+2^{-16})^s\le 2^{-(\kappa+1)}$. The opening carries $129+16{,}377s$ elements and $16{,}376+134{,}225{,}884s$ digests. Generating the quotient and folded words takes roughly $5N$ field multiplications, which alone project to $0.00507N$ seconds. [FRI proximity analysis, §8](https://eccc.weizmann.ac.il/report/2020/083/) · [FRI and evaluation binding, §4](https://eprint.iacr.org/2022/1216)

**Timing.** We multiply operation counts by local medians on an Apple M4 Pro using NTL 11.5.1 and OpenSSL 3.4.0. A field multiplication takes 1.0143 ms and an internal Merkle hash takes 0.3556 µs. FGI builds seven folded layers per opening. Rank Ligero uses its cached matrix and tree. Timings exclude commitment generation, transfer, and serialization. [PCS benchmark methodology](https://github.com/LayerZero-Labs/pcs-benchmarks/blob/main/docs/methodology.md#communication-accounting)

<details>
<summary>Operation counts for reproducing the CPU estimates</summary>

Order the counts as field multiplications, additions, squarings, square roots, leaf hashes, and internal hashes. Multiply by the respective nanosecond costs $(1014291.992,199.327,681480.469,693316.078,13427.943,355.618)$, sum, and divide by one billion.

- FGI uses $(243968,243960,16383,286720,65024,65017)$ for proving and $(21\ell+4743,21\ell+4749,16383,127\ell,14\ell+512,91\ell+511)$ for verification.
- Rank Ligero uses $(16384,16383,16383,0,0,0)$ for proving and $(256t,254t+127,16383,0,128t,136t)$ for verification.
- For the direct RS verifier, write $P=16376s$ and $C=512\cdot127$. The verifier uses $(P+C+8s+27,4P+C+4s,P+65535,0,2P+512,134242260s+511)$, including quotient batch inversion and reconstruction of the terminal word.

</details>
