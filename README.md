# Sharp scalar sum-of-squares bounds and local symmetries for seven-qubit error detection

**Chucheng Xiang** · [Email](mailto:xcc2020@mail.ustc.edu.cn) · [ORCID 0009-0000-3310-5528](https://orcid.org/0009-0000-3310-5528)

[Preprint (PDF)](paper/main.pdf) · [LaTeX](paper/main.tex) · [References](paper/references.bib) · [Citation](CITATION.cff) · [SHA-256 manifest](SHA256SUMS)

[Open Quantum Problem A49](https://openquantumproblems.com/p/A49) asks for the largest dimension of a seven-qubit subspace detecting all single-qubit errors. The true maximum is **24 or 25**. This archive establishes the exact integer cutoff of two scalar sum-of-squares (SOS) relaxations and restricts the possible local symmetries of a hypothetical dimension-25 code. **It neither constructs nor excludes such a code.**

## Results

**Theorem 1 — sharp scalar cutoffs.** Let $E$ range over all 21 nonidentity one-site Pauli operators. Take real and imaginary parts as real variables and impose only the stated equalities.

| Coordinates | Equations | Total degree | Feasible integers |
| --- | --- | ---: | --- |
| Projector | $P=P^\dagger=P^2$, $\operatorname{Tr}P=K$, $PEP=\operatorname{Tr}(PE)P/K$ | 4 | $1,\ldots,25$ |
| Encoding isometry | $V\in\mathbb C^{128\times K}$, $V^\dagger V=I$, $V^\dagger EV=\operatorname{Tr}(V^\dagger EV)I/K$ | 8 | $1,\ldots,25$ |

Feasibility means that a normalized linear functional is nonnegative on all squares through the degree limit and vanishes on every allowed polynomial multiple of each equation. The cutoffs are unchanged for pure codes (all error-compression scalars zero). The dimension-25 witness is rational. The isometry proof tests all six logical contraction families; averaging only invariant test polynomials would not suffice. At dimension 26 a single integer dual certificate works without purity bins.

**Theorem 2 — conditional local symmetries.** If a dimension-25 code exists, its group of local product symmetries in $PU(2)^7$, without site permutations, is finite and solvable and acts faithfully on the code up to phase. Element orders belong to $\{1,2,3,4,6,8\}$. Every element of order three has support at least six, and each Sylow 3-subgroup has order at most three. This does not require purity or a nontrivial symmetry.

The dimension-26 exclusion was already known from the [earlier proof](https://doi.org/10.5281/zenodo.25004278). The new upper certificate is a different route to that exclusion. The scalar cutoff does not cover arbitrary four-copy constraints, extra matrix inequalities or a complete SDP hierarchy.

## Reproduce the checks

On Linux with Bash, Python **3.10+** and a C++17 compiler, run from the repository root:

```bash
bash verify_all.sh
```

This verifies the distributed SHA-256 hashes, builds the C++ checker in a temporary directory, runs every verification path, and exits with status 0 on success. No downloads, solver, TeX installation or third-party Python packages are needed. The compiler is `g++` when available and `c++` otherwise; set `CXX` to override it. The final line is:

```text
PASS: all exact replays and regression tests completed.
```

The scripts verify fixed data; they do not repeat the optimization that suggested them. The mathematical reductions, including the support-four argument needed by the order-12 test, are in the paper. This is an exact computational proof, not a proof-assistant formalization.

### Individual checks

```bash
python3 -I -B src/check_quartic.py
python3 -I -B src/check_lift.py
python3 -I -B src/check_dual.py
g++ -std=c++17 -O3 -Wall -Wextra -Werror src/verify_orders.cpp -o orders
./orders
python3 -I -B src/check_adversarial.py
```

* `check_quartic.py` accepts the **earlier** projector-only witness and verifies that its mixed trace is exactly `-131332233499/3750000000000`. This is a negative control, not the final isometry witness.
* `check_lift.py` requires the old witness to fail with a negative pivot in the one-pair `2+0` block of shape `(4,0,3,0,0,0)`. It then checks the **final** witness: 2,220 equation tests, 918 blocks, 17,136 coefficient rows and 12,867 positive pivots. The six ranks are `1173 2326 2288 2480 2318 2282`. Zero pivots must have zero remaining rows.
* `check_dual.py` checks 603 equality multipliers, 236 positive definite matrices (maximum order 27), and 1,390 positive pivots. The constant is `-2010691608708247`, the residual coefficient norm is `26230725`, and the relative error budget is exactly `234973575475200/339806881871693743 < 1/1400`.
* `verify_orders.cpp` checks 15,792,961 normalized tuples. Order-three supports 4, 6 and 7 survive the integer sieve; Lemma 8.2 eliminates support 4. The order-12 row uses that lemma. See Sections 7–8 for the finite cutoff, erasure bounds and group argument.
* `check_adversarial.py` imports none of the other checkers. It reconstructs both dual triangles, the projector equations and all 918 final blocks using the local invariant Gram inverse, four-qubit highest weights and every physical permutation separately. Its alternative polynomial chart has 25,272 coefficient rows with the same six ranks. It also checks a rank-24 code, a non-pure rank-four control, a real-coordinate Gram, 128 seeded non-invariant quartic squares and direct ideal products. The sampled checks supplement the full block test.

For a stricter build of the order sieve with GCC:

```bash
g++ -std=c++17 -O3 -Wall -Wextra -Werror -D_GLIBCXX_ASSERTIONS \
    -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all \
    src/verify_orders.cpp -o orders
./orders
```

## Certificates and integrity

The files are gzip-compressed JSON with integer payloads. Appendix A specifies the contraction conventions, normalization, signed orbits, diagram labels and matrix packing. In both primal files the field `moments` stores **contractions**, not orthonormal-basis coefficients.

| File | Role | SHA-256 of compressed bytes |
| --- | --- | --- |
| [quartic.json.gz](certificates/quartic.json.gz) | Projector-only negative control | `47c4e8cb7dd82eb0daba2e899aba1b38e560f58645dd608f2c241cce40fa141d` |
| [logical-eight.json.gz](certificates/logical-eight.json.gz) | Final pure dimension-25 witness for both systems | `03a9c2e08071a2ab1822d6358461e6b5b7b8a1eaadb8e4968c1901eb680aff1f` |
| [general-26.json.gz](certificates/general-26.json.gz) | Unrestricted dimension-26 dual | `3bd7f6434d7e3d8d1318b50af693c1cbc71422f7411299f1f36ba5886b6e0ca2` |

`sha256sum -c SHA256SUMS` checks all distributed files other than the manifest itself. To rebuild the PDF without changing a manifest-tracked file, use a separate build directory:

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

The paper uses standard LaTeX packages including `amsmath`, `amsthm`, `mathtools`, `booktabs`, `microtype`, `fancyhdr`, `hyperref` and Latin Modern fonts. PDF bytes can depend on the TeX distribution.

## Citation and license

Chucheng Xiang. *Sharp scalar sum-of-squares bounds and local symmetries for seven-qubit error detection*. Preprint and certificate archive, version 1.0.0, 2026.

```bibtex
@misc{XiangSevenQubitSOS2026,
  author = {Xiang, Chucheng},
  title = {Sharp scalar sum-of-squares bounds and local symmetries for seven-qubit error detection},
  year = {2026},
  note = {Preprint and certificate archive, version 1.0.0}
}
```

[MIT license](LICENSE). Contact: [xcc2020@mail.ustc.edu.cn](mailto:xcc2020@mail.ustc.edu.cn).
