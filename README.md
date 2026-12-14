# Minimum-cut bridges and unavoidable cycles in holographic graph entropies

**Dehao Lin** · School of Physics, Sun Yat-sen University, Guangzhou, China · [lindh9@mail2.sysu.edu.cn](mailto:lindh9@mail2.sysu.edu.cn)

[Preprint (14 pages)](paper/C1234_bridge_manuscript.pdf) · [LaTeX source](paper/C1234_bridge_manuscript.tex) · [Release v1.0.0](https://github.com/LeoLam233/holographic-entropy-bridges/releases/tag/v1.0.0) · [Zenodo](https://doi.org/10.5281/zenodo.24435200)

## Results

The [bridge criterion](paper/C1234_bridge_manuscript.tex#L161) characterizes the entropy vectors for which a single bridge can realize the minimum cut between two groups of boundary colors. Cutting an arbitrary realization along an optimal partition gives lower bounds on the number of cycles required to realize the entropy vector.

The six-party extreme ray 110 has no finite forest realization, even with repeated terminal colors. For every $k\ge 1$, gluing $k$ copies gives an [extreme ray](paper/C1234_bridge_manuscript.tex#L416) on $5k+1$ parties with minimum cycle rank $k$. Every realization contains at least $k$ vertex-disjoint cycles.

[Section 8](paper/C1234_bridge_manuscript.tex#L660) gives the lifting results for conjectures C1 and C2 and the six-party counterexamples to C3 and C4. It also compares the latter with [Ju and Czech’s seven-party example](https://arxiv.org/abs/2611.21726v1).

## Computational checks

Run the commands below from the repository root with Python 3.10 or later.

### Ray 110

The first script verifies the [forest-exclusion certificate](reproduction/C3/c3_certificate.json). The second checks the graph witness, cut values, extremality and examples of cyclic covers. Both use the standard library. See [Appendix A](paper/C1234_bridge_manuscript.tex#L734) and the [detailed proof in Chinese](reproduction/C3/C3_PROOF.md).

```sh
python -B reproduction/C3/verify_c3.py
python -B reproduction/C3/verify_ray110.py
```

### Bridges and lifting examples

The bridge verifier checks all 4,096 masks of the two-block example and the ranks in the marked-port example. The C1 and C2 scripts check splitting and fine-graining on the [Fletcher graphs](reproduction/C1_C2/fletcher_graphs.json) and on test networks. The [requirements file](reproduction/requirements.txt) pins the tested NumPy and SciPy versions.

```sh
python -m pip install -r reproduction/requirements.txt
python -B reproduction/verify_bridge_examples.py
python -B reproduction/C1_C2/verify_quartic_c1.py
python -B reproduction/C1_C2/verify_c2.py reproduction/C1_C2/fletcher_graphs.json
```

The C1 script also accepts `--catalog /path/to/graphs.json` for rows 5, 55, 294 and 532 of the [six-party graph catalogue](https://raw.githubusercontent.com/sergiohc95/holographic-entropy-cone/36ff9c38c1a08e93222a327951c5d82c93e6c990/data/n%3D6/graphs.json). These row numbers refer to the 4,161-graph snapshot described in the [IRSI note](https://irsi.ai/notes/moon-holo-lean/), with SHA-256 `2d09da4fec8710d3a2b21f73825cb4d0ffe7374c30ffab8022b80b3cfa9c2b98`.

## Data and licenses

The inputs for rays 110, 145 and 168 come from [Austen M. Fletcher’s dataset](https://doi.org/10.5281/zenodo.22020364). The [Fletcher MIT notice](reproduction/C1_C2/LICENSE-FLETCHER) also covers the witness transcribed in the ray-110 verifier.

The manuscript and original documentation are licensed under [CC BY 4.0](LICENSE-CONTENT.md). The original verification code is licensed under the [MIT license](LICENSE).

[Citation metadata](CITATION.cff) · [File checksums](SHA256SUMS.txt)
