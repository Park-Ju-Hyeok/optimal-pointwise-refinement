# Optimal Pointwise Refinements of the Convexity Inequality for p > 2

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25136413.svg)](https://doi.org/10.5281/zenodo.25136413)

**Author:** Park JuHyeok ([ORCID 0009-0003-7180-273X](https://orcid.org/0009-0003-7180-273X))  
**Status:** working draft · 2026-12-12  
**Paper:** [`paper/main.pdf`](paper/main.pdf) (source: [`paper/main.tex`](paper/main.tex))

## Abstract

For p > 2 and a, b ≥ 0 we determine the best constants in

```math
\frac{a^p+b^p}{2} \ge \left(\frac{a+b}{2}\right)^p + c_p\,|a-b|^p + \frac{C_p}{4}\,(a-b)^2\min(a,b)\left(\frac{a+b}{2}\right)^{p-3}, \qquad c_p=\frac{2^{p-1}-1}{2^p}.
```

With s = |a−b|/(a+b) and B = 2^(p−1) − 1:

```math
F_p(s)=\frac{(1+s)^p+(1-s)^p}{2}-1-Bs^p
```

```math
K_p(s)=\frac{F_p(s)}{s^2(1-s)}, \qquad C_p=\inf_{0\lt s\lt 1}K_p(s).
```

## Main results

```math
C_p=\begin{cases}
\dfrac{p(p-1)}{2}, & p\gt 3,\\
3, & p=3,\\
p\,(2^{p-2}-1), & \alpha\le p\lt 3,\\
K_p(s^{\ast}(p)), & 2\lt p\lt \alpha,
\end{cases}
```

with α ≈ 2.5453867569165681529.

`α` is the unique zero in (2, 3) of `H(p) = p − 5 + (11 − 3p)·2^(p−3)`.

Further results: `C_p/(p−2) → c₂ ≈ 1.351189831692919` as `p → 2⁺` (minimiser `s* → s₀ ≈ 0.9135193601`), and the closed bound `C_p ≥ 0.974677 · p(2^(p−2) − 1)` on `2 < p < 3`.

## Proof status — read this first

The paper separates three levels of assurance and tags every result:

| Tag | Meaning | Where it applies |
|---|---|---|
| **[A]** | complete analytic proof written in the paper | reduction to `K_p`; first inequality and optimality of `c_p`; endpoint values; uniqueness of `α`; `p = 3`; `p ≥ 4`; small-`s` regimes; coefficient and tail bounds |
| **[CA]** | reduced to finitely many sign checks done by interval arithmetic | `3 < p < 4`, `α ≤ p < 3`, `2 < p < α`, the `p → 2⁺` limit, practical bound (C2′) |
| **[Cond]** | conditional on a stated check that has not been executed | *(none in the current version)* |

Reproduction status: all `mpmath`-based checks (C2′, C1 including its tail, the `3<p<4` and `α≤p<3` regions, cross-checks) were re-run and reproduce the reported box counts — see [`verification/README.md`](verification/README.md). The Arb-based checks (`python-flint`, `2<p<α` regions) were also run successfully by the author; only their final log lines are archived so far. This is not a machine-checked formal proof. Open items are in Section 9 of the paper.

## Repository layout

```
paper/main.tex           LaTeX source
paper/main.pdf           compiled paper
scripts/sanity_check.py  multiprecision (not interval) sanity check of the constants
verification/code/       verification scripts (mpmath / python-flint)
verification/logs/       run logs and environment
verification/run_all.sh  re-run everything that needs only mpmath + sympy
```

## Reproduce

```bash
# build the paper
cd paper && latexmk -pdf main.tex

# numerical sanity check (needs: pip install mpmath)
python3 scripts/sanity_check.py

# rigorous-style interval checks (mpmath + sympy), ~6 min
bash verification/run_all.sh
```

`sanity_check.py` uses ordinary 40-digit arithmetic on grids. It confirms that the reported constants are numerically consistent, but it is **not** a rigorous certificate.

## Citation

See [`CITATION.cff`](CITATION.cff) (GitHub's *Cite this repository* button), or cite the archived version:

> Park JuHyeok. *Optimal Pointwise Refinements of the Convexity Inequality for p > 2* (v0.1.1, working draft). Zenodo, 2026. https://doi.org/10.5281/zenodo.25136413

## AI-assistance statement

This work was produced with substantial AI assistance. The mathematical content comes from the author's working reports (themselves prepared with AI assistance); the LaTeX paper, this repository's structure, and several verification and cross-check scripts were prepared with Claude (Anthropic). The author takes responsibility for the contents. The paper has **not been peer reviewed**; the computer-assisted parts rely on interval arithmetic (mpmath / python-flint) and are not formally machine-verified. Errors are possible — please open an issue if you find one.

## License

- **Code** (`scripts/`, `verification/`): MIT — see [`LICENSE`](LICENSE).
- **Paper text** (`paper/`): CC BY 4.0 — https://creativecommons.org/licenses/by/4.0/ (you may share and adapt with attribution to Park JuHyeok).

## Integrity

`CHECKSUMS.sha256` lists SHA-256 digests of the compiled paper. Verify with `sha256sum -c CHECKSUMS.sha256` (Linux/macOS) or `Get-FileHash paper\main.pdf -Algorithm SHA256` (PowerShell). For a permanent, citable archive with a DOI, link this repository to Zenodo and create a GitHub release.
