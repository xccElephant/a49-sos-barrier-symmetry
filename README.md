# Sum-of-squares barriers, coupled degree-six relaxations, and Clifford-hierarchy local symmetries for seven-qubit error detection

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25572954.svg)](https://doi.org/10.5281/zenodo.25572954)

**Chucheng Xiang** · [Email](mailto:xcc2020@mail.ustc.edu.cn) · [ORCID 0009-0000-3310-5528](https://orcid.org/0009-0000-3310-5528)

[Preprint (PDF)](paper/main.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [Changelog](CHANGELOG.md) · [Citation](CITATION.cff) · [SHA-256 manifest](SHA256SUMS)  
**Zenodo DOI:** Concept [`10.5281/zenodo.25572954`](https://doi.org/10.5281/zenodo.25572954) (all versions) · `v2.0.0`: [`10.5281/zenodo.25573058`](https://doi.org/10.5281/zenodo.25573058) · `v1.0.0`: [`10.5281/zenodo.25572955`](https://doi.org/10.5281/zenodo.25572955) · [aiXiv:2612.07093](https://aixiv.online/abs/2612.07093) · [hexagon:2612.03946v2](https://hexagonmath.org/2612.03946v2)

[Open Quantum Problem A49](https://openquantumproblems.com/p/A49) asks for the largest dimension of a seven-qubit subspace detecting all single-qubit errors. The true maximum is **24 or 25**. Version 2.1.0 refines version 2.0.0 (`aiXiv:2612.07093`, `hexagon:2612.03946v2`), consolidating and extending version 1.0.0 (`hexagon:2612.03946v1`): it establishes sharp scalar sum-of-squares (SOS) cutoffs, classifies local unitary product symmetries into the physical Clifford hierarchy, and provides exact rational dimension-25 witnesses for coupled degree-six site-resolved, repeated-axis, impure erasure-complement, and dynamic spectral-gap semidefinite relaxations—together with an explicit active degree-six non-saturation cut on the biased chord. **It neither constructs nor excludes a dimension-25 code.**

## Main Results

**Theorem 1 — sharp scalar cutoffs and four-copy closure.** For the 21 nonidentity single-site Pauli operators $E$, imposing only the stated real-coordinate equalities:

| Coordinates | Equations | Total degree | Feasible integers |
| --- | --- | ---: | --- |
| Projector | $P=P^\dagger=P^2$, $\operatorname{Tr}P=K$, $PEP=\operatorname{Tr}(PE)P/K$ | 4 | $1,\ldots,25$ |
| Encoding isometry | $V\in\mathbb C^{128\times K}$, $V^\dagger V=I$, $V^\dagger EV=\operatorname{Tr}(V^\dagger EV)I/K$ | 8 | $1,\ldots,25$ |

Both cutoffs hold separately for pure and general codes, with rational dimension-25 witnesses and a single unbinned integer dual excluding dimension 26. Furthermore, every four-copy positive operator inequality $\operatorname{Tr}(A(P^{\otimes k}\otimes Q^{\otimes(4-k)}))\ge0$ ($A\succeq0$, $Q=J\overline{P}J^\dagger$) is a degree-8 encoding SOS and therefore holds automatically for any lifted witness.

**Theorem 2 — local product symmetries and physical Clifford-hierarchy dichotomy.** If a genuine $((7,25,2))_2$ code exists, its group $G\le PU(2)^7$ of local product symmetries (without site permutations) is finite, solvable, and projectively faithful on the code:

* Every two-site product Pauli symmetry splits the code into eigenspaces of dimensions $13$ and $12$.
* Projective order 6 is excluded; element orders lie in $\{1,2,3,4,8\}$. Every element of order 3 has support at least 6, and Sylow 3-subgroups have order at most 3.
* Any element of order 8 forces the code to be **pure**, forces $G$ to be a finite 2-group of exponent 8, and forces the diagonal subgroup in an order-8 eigenbasis to be cyclic of order 8.
* Up to a single fixed local change of basis per site (independent of the group element), all of $G$ lifts into the third physical Clifford level $\mathcal{C}_3^{(7)}$ ($\langle T, X\rangle^{\otimes 7}$ up to phase); whenever $G$ has no element of order 8—in particular, for every **impure** code—all of $G$ lifts into the second physical Clifford level $\mathcal{C}_2^{(7)}$ ($\langle H, S\rangle^{\otimes 7}$ up to phase).

**Theorem 3 — coupled degree-six site-resolved, repeated-axis, and spectral-gap SDP barriers.** The version-1 witness `logical-eight.json.gz` fails the nonlinear single-orbit weight-mass identity $W_{ij}=\mathcal{L}(A_iA_j)=\mathcal{L}(A_i)\mathcal{L}(A_j)$ with exact $A_2$-variance `7991580783813565071/160000000000000000000000`. Replacing it with exact rank-one-covariance four-copy tensors (`factorized.json.gz` pure; `uniform.json.gz` uniformly biased at $A_1=1/1000$, $r_i=1/7000$) yields two exact rational coupled degree-6 dimension-25 barriers covering the **entire** physically admissible third paired-moment interval $p_3\in[L,U]$:

| Branch | Entries | Verifier blocks / rows / rank | Continuation PSD checks | Exact $\lambda_{\min}^+$ bracket (center) |
| --- | ---: | ---: | ---: | --- |
| Pure Rains ($K=24$) | 9,769 | 354 / 10,079 / 1,143 | control | — |
| Pure ($K=25$) | 9,769 | 354 / 10,079 / 7,535 | 106 (full $[L,U]$) | $(1949111677096999, +1)/10^{24}$ |
| General Rains ($K=24$) | 20,178 | 216 / 5,220 / 729 | control | — |
| Biased ($K=25$, $r_i=1/7000$) | 20,178 | 208 / 5,190 / 4,654 | 82 (full $[L,U]$) | $(1133414701, +1)/10^{24}$ |

**Honest limitation — degree six is not saturated.** For distinct sites $a\ne b$, the active three-coordinate inequality
$$0\le m\big((2R_bS_aQ+R_bS_aS_b)^\dagger(2R_bS_aQ+R_bS_aS_b)\big)=4m(\texttt{AAbPb})+4m(\texttt{AAbPab})+m(\texttt{AABaaB})$$
evaluates to `5/56` on Rains's $K=24$ code and `171558384813455321056519/9019431321600000000000000 > 0` on the pure $K=25$ center, but is strictly negative (`-1392702743428107559/78125000000000000000 < 0` at center, and negative at both endpoints) along the entire displayed biased chord (`certificates/next-cut.json`). Concrete tightening therefore remains open inside degree six.

## Reproduce the checks

On Linux with Bash, Python **3.10+**, and a C++17 compiler, run from the repository root:

```bash
# Full v1 + v2 verification (requires numpy, scipy, python-flint for standalone.py)
bash verify_all.sh

# Standard-library-only subset (all v1 checks + v2 order-6/8 symmetry, variance, and parity)
bash verify_all.sh --stdlib-only
```

No SDP solver, commercial license, TeX installation, or network access is needed. Set `CXX` to override the C++17 compiler (`g++` by default).

### Individual checks

```bash
# Version 1 scalar SOS cutoffs, K=26 dual, and prime-power/order-12 sieve (stdlib only)
python3 -I -B src/check_quartic.py
python3 -I -B src/check_lift.py
python3 -I -B src/check_dual.py
g++ -std=c++17 -O3 -Wall -Wextra -Werror src/verify_orders.cpp -o /tmp/orders && /tmp/orders
python3 -I -B src/check_adversarial.py

# Version 2 order-6/8 sieves, joint8 diagonal involutions, single-orbit variances, and parity (stdlib only)
g++ -std=c++17 -O3 -Wall -Wextra -Werror src/verify_orders_6_8.cpp -o /tmp/orders68 && /tmp/orders68
python3 -I -B src/verify_symmetry_v2.py

# Version 2 coupled site-resolved, repeated-frame, and spectral-gap verifier (numpy, scipy, python-flint)
python3 -I -B src/standalone.py --only pure
python3 -I -B src/standalone.py --only bias
```

All Python verifiers use unconditional checks (zero `assert` statements) and run identically under `python3 -I`, `python3 -O`, and `python3 -I -O`. The negative value printed by `standalone.py` on `out-of-hierarchy two-row test:` for the biased branch is the expected non-saturation control of Proposition 11.2.

## Certificates and integrity

| File | Role | SHA-256 |
| --- | --- | --- |
| [quartic.json.gz](certificates/quartic.json.gz) | v1 projector-only negative control | `47c4e8cb7dd82eb0daba2e899aba1b38e560f58645dd608f2c241cce40fa141d` |
| [logical-eight.json.gz](certificates/logical-eight.json.gz) | v1 pure degree-8 encoding witness | `03a9c2e08071a2ab1822d6358461e6b5b7b8a1eaadb8e4968c1901eb680aff1f` |
| [general-26.json.gz](certificates/general-26.json.gz) | Unrestricted dimension-26 dual | `3bd7f6434d7e3d8d1318b50af693c1cbc71422f7411299f1f36ba5886b6e0ca2` |
| [factorized.json.gz](certificates/factorized.json.gz) | v2 pure rank-1-covariance 4-copy tensor | `9b7e33a6b3a0b4002b50043e96b2b46aad1be8eaabab38a4bac9d4a6594ba57a` |
| [uniform.json.gz](certificates/uniform.json.gz) | v2 biased ($r_i=1/7000$) 4-copy tensor | `514ce0d75af6d60a0729da2ced828cf9df55fecf2e0a354c1ca5fd7b80af97e2` |
| [pure-central.json.gz](certificates/pure-central.json.gz) | v2 coupled pure central $K=25$ witness (9,769 entries) | `1dba58a33ae5af9ccc7b5ff1210ce55c4373b23b448b030dbf2c957bcbc55e1d` |
| [pure-lo.json.gz](certificates/pure-lo.json.gz) | v2 coupled pure lower-$p_3$ endpoint | `08b7c8745d11f777b5e9ec987754f09c5f243e25cdd091c680f4f09bd0b6011e` |
| [pure-hi.json.gz](certificates/pure-hi.json.gz) | v2 coupled pure upper-$p_3$ endpoint | `24e91bc331a9896d76af683d575861b20c8617b186ebc1a05099e625c0b3e074` |
| [pure-rains.json.gz](certificates/pure-rains.json.gz) | v2 pure Rains $K=24$ control | `afb22d8167e016442c57737f67c71635a5431aa37766a72d641610d82ecef4e8` |
| [biased-cuts.json.gz](certificates/biased-cuts.json.gz) | v2 coupled biased central $K=25$ witness (20,178 entries) | `1a4243b080bc329257d8e1ecc6f331110affc7165dad87fffd9cf93daeabf09a` |
| [biased-lo.json.gz](certificates/biased-lo.json.gz) | v2 coupled biased lower-$p_3$ endpoint | `43b138139c8854a62f7a175f55460b0dbae0cb893f76dc2b07269f790b1fb9f2` |
| [biased-hi.json.gz](certificates/biased-hi.json.gz) | v2 coupled biased upper-$p_3$ endpoint | `18e1b168204fdbf4ae704843f1b3dcdbcb45987741cf82a0debc6e0d49e75826` |
| [biased-rains.json.gz](certificates/biased-rains.json.gz) | v2 general Rains $K=24$ control | `0aeeb90dc8b9d3323f7e20d1243ca14e41397cca19b15c68c3ce3357ac3cc534` |
| [next-cut.json](certificates/next-cut.json) | Active 3-coordinate degree-6 non-saturation cut | `06674415f2bf006eb2a481e9630d66043242cb356bd83b3716cf5d556f684d85` |
| [next-values.json](certificates/next-values.json) | Exact rational evaluations of `next-cut.json` | `53fd84a6737e14fd1067a67ad7d9e43d3f19e273e30e7c6b59933d7b9e9d57dd` |

`sha256sum -c SHA256SUMS` checks all distributed files other than the manifest itself. To rebuild the PDF in an isolated temporary directory:

```bash
build=$(mktemp -d)
cp paper/main.tex paper/references.bib "$build/"
(
  cd "$build"
  pdflatex -halt-on-error main.tex
  bibtex main
  pdflatex -halt-on-error main.tex
  pdflatex -halt-on-error main.tex
)
printf 'Rebuilt paper: %s/main.pdf\n' "$build"
```

## Citation and license

Chucheng Xiang. *Sum-of-squares barriers, coupled degree-six relaxations, and Clifford-hierarchy local symmetries for seven-qubit error detection*. Preprint and certificate archive, version 2.1.0, 2026. Concept DOI: [`10.5281/zenodo.25572954`](https://doi.org/10.5281/zenodo.25572954) (previous version DOIs: `v2.0.0` [`10.5281/zenodo.25573058`](https://doi.org/10.5281/zenodo.25573058), `v1.0.0` [`10.5281/zenodo.25572955`](https://doi.org/10.5281/zenodo.25572955)).

```bibtex
@misc{XiangSevenQubitSOS2026v2,
  author = {Xiang, Chucheng},
  title = {Sum-of-squares barriers, coupled degree-six relaxations, and Clifford-hierarchy local symmetries for seven-qubit error detection},
  year = {2026},
  doi = {10.5281/zenodo.25572954},
  url = {https://doi.org/10.5281/zenodo.25572954},
  note = {Preprint and certificate archive, version 2.1.0 (Concept DOI 10.5281/zenodo.25572954; v2.0.0 DOI 10.5281/zenodo.25573058; aiXiv:2612.07093; hexagon:2612.03946v2)}
}
```

[MIT license](LICENSE). Contact: [xcc2020@mail.ustc.edu.cn](mailto:xcc2020@mail.ustc.edu.cn).
