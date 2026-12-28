# A Log-Free Cube-Root Lower Bound for Chowla's Cosine Problem

Peiwei Wu and Qian Peng  
December 28, 2026 · Version 1.0.0

Qian Peng is the corresponding author. Contact [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

[Read the preprint](main.pdf) or [open the LaTeX source](main.tex).

## Result

For every nonempty finite set $A$ of distinct positive integers,

$$
-\min_{x\in\mathbb R}\sum_{a\in A}\cos(2\pi ax)
\ge c\,|A|^{1/3},\qquad c=2^{-2^{116}}.
$$

The estimate has no logarithmic loss and no diameter restriction. The explicit constant is conservative. The proof uses a common measure on triples summing to zero and a square function built from odd convolution kernels.

Section 7 gives an example for which the untruncated defect grows cubically. This limits what the defect estimate can prove. The example has square-root depth, so it gives no evidence that the exponent $1/3$ is optimal. Appendix A gives a shorter proof of a weaker estimate with a logarithmic loss.

The [prime-square counterexample reported by Zhang](https://github.com/shengtongz/chowla-cosine-counterexample) rules out a uniform positive constant times the square root of the cardinality. The optimal growth rate of the smallest possible depth remains open.

## Exact checks

Run the standalone script with Python 3.8 or later. It uses only the standard library, reads no input files and needs no network access.

```sh
python3 -I -S -B verify.py
```

A successful run prints `All checks passed.` and exits with status 0. The checks stay active under `python3 -O`.

| Check | Coverage |
| --- | --- |
| Constants | Kernel bounds, scale separation, interpolation, truncation and absorption. Large powers are compared through their exponents. |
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

Peiwei Wu and Qian Peng. *A Log-Free Cube-Root Lower Bound for Chowla's Cosine Problem*. Unpublished preprint, December 28, 2026. The [citation metadata](CITATION.cff) identifies the verification software and gives the preprint as the preferred citation. The [Zenodo metadata](.zenodo.json) describes the preprint.

## Author contributions and AI disclosure

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
