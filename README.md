# A Log-Free Cube-Root Lower Bound for Chowla's Cosine Problem

Peiwei Wu and Qian Peng  
First release on December 28, 2026 · Version 1.0.0

Qian Peng is the corresponding author. Contact [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

**Expanded source, December 30, 2026.** [Read the current manuscript source](main.tex). The [supplied PDF](main.pdf) is the original first release. It contains the dyadic proof for unit coefficients. The expanded source adds the explicit bound below, results on negative values and phases, and a revised proof of the restriction estimate in Appendix A. The work on smoothing and reverse maximal estimates in this expansion benefited from Xiyu Hu's approach to Chowla's cosine problem.

## Results in the expanded source

For every nonempty finite set $A$ of positive integers, put $n=|A|$ and $F_A(x)=\sum_{a\in A}\cos(2\pi ax)$. With $M(A)=-\min_{\mathbb R}F_A$ and $m=2M(A)$ we prove

$$
2n<51m(m-1)\|F_A\|_1,\qquad M(A)>(n/204)^{1/3}.
$$

All circle integrals use probability measure. No bound depends on the largest frequency.

* For $C(x)=\sum_{a\in A}d_a\cos(2\pi ax)$ with arbitrary $64/65\le d_a\le66/65$, the integral $\int_0^\infty s^2|\{x\in[0,1): C(x)<-s\}|^2\,ds$ is bounded below by an absolute positive multiple of $n$. The order is sharp on consecutive frequencies with unit coefficients.
* For $C_\theta(x)=\sum_{a\in A}\cos(2\pi ax+\theta_a)$ with arbitrary real phases, put $D_\theta=\min(\max C_\theta,-\min C_\theta)$. Then $n<32000D_\theta^2\min(M(A),D_\theta^2)$, so both extrema have magnitude greater than $n^{1/4}/14$. For $A=\{1,\ldots,n\}$ the least possible $D_\theta$ has order $\sqrt n$.
* With positive amplitudes $p_a$ and arbitrary phases, put $S_j=\sum_{a\in A}p_a^j$. If $S_2 S_6\le(1+2^{-24})S_4^2$, the maximum and negative minimum of the weighted sum both exceed $S_4^{1/4}/30$.

The main proof tests a convolution inequality using derivatives of exponential averages. The phase argument uses the autocorrelation on one edge of the triangle. Appendix A gives an independent proof of the cube-root exponent with all phases zero via odd Fourier bands restricted to arbitrary measurable supports. Its cubic-defect example limits that argument. It leaves the optimal depth exponent undetermined. Appendix B gives a scalar comparison with logarithmic loss.

## Exact checks

Run the standalone script with Python 3.8 or later. It uses only the standard library, reads no input files and needs no network access.

```sh
python3 -I -S -B verify.py
```

A successful run prints `All checks passed.` and exits with status 0. The checks stay active under `python3 -O`.

| Check | Coverage |
| --- | --- |
| Constants | Kernel bounds, scale separation, interpolation, truncation and absorption. Large powers are compared through their exponents. |
| Resolvents and tails | Polynomial coefficients in the derivative estimates, Hessian bounds, 243 coefficient lists and nine two-state examples with 32 paths each. |
| Phases | All 243 test fields on a fixed asymmetric five-point triangle model, 243 amplitude lists and sign blocks of lengths 1 through 256 in powers of two. |
| Positivity | Stars with positive leaves, the signed exception for intervals and 1,458 signed translate tests. |
| Sparse Haar estimate | 13,134 tree and threshold cases, plus three tests on a depth-20 tree at the proof's density threshold. |
| Triple measure | 126 vector tests and 4,032 sign and spectrum tests on the product of two cyclic groups of order four. |
| Truncation | All 1,089,936 ordered pairs on the cyclic group of order 1,044. Two points survive the illustrative cutoff, with positive discarded energy. |
| Cubic defect | Distinct differences and residues for $4\le r\le18$, with fourth-moment counts through $r=9$. |
| Additional examples | A Sidon construction for 51 primes and an exact polynomial calculation for the frequencies 1 and 2. |

The finite calculations illustrate the identities and check the numerical choices. The continuum estimates are proved in the paper. The cyclic example uses an auxiliary odd field and its own threshold.

## Build and verify the files

The source uses pdfLaTeX with Latin Modern, AMS packages, geometry, microtype, xcolor and hyperref. The bibliography is part of the source. From this directory, build into a separate directory to keep the supplied PDF and checksums intact.

```sh
mkdir -p build
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build main.tex
```

To check the five distributed files listed in the manifest, run the following command on macOS.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

On systems with GNU coreutils, use `sha256sum -c SHA256SUMS.txt`. The manifest covers `CITATION.cff`, `README.md`, `main.pdf`, `main.tex` and `verify.py`. It excludes itself and `.zenodo.json`.

## Citation

Peiwei Wu and Qian Peng. *A Log-Free Cube-Root Lower Bound for Chowla's Cosine Problem*. First release, December 28, 2026. The [citation metadata](CITATION.cff) identifies the verification software and gives the preprint as the preferred citation. The [Zenodo metadata](.zenodo.json) describes the preprint.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
