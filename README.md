# A one-layer formula for the stacking entropy of hard spheres

Xulei Sun · Yale University · [xulei.sun@yale.edu](mailto:xulei.sun@yale.edu)

[Read the paper](main.pdf) · [LaTeX entry point](main.tex) · [Calculations](anc/)

In a close packing of spheres, a half turn of the crystal above one layer
changes that layer from hexagonal to cubic stacking. The paper expresses the
resulting entropy gain through the displacement law of the layer itself.

## Results

* **Layer formula** (Theorem 1). For the linear contact inequalities at close
  packing, the gain per site is exactly $b_F-b_H$, a difference of two
  nonnegative Bhattacharyya distances. The two stacking sequences around the
  layer are arbitrary. Theorem 2 gives the corresponding bulk formula for
  periodic stackings, including relaxation of the common strain.
* **Harmonic crystal** (Theorem 3). For equal springs the gain exceeds
  $0.001122$ per site for every pair of semi-infinite stacking sequences.
  Every periodic stacking has lower harmonic entropy than FCC by at least
  $0.001430D+0.00020E$ per sphere, in units of $k_B$. Here $D$ is the frequency
  of hexagonal layers and $E$ that of runs of at least two equal steps in the
  stacking word.
* **Hard walls** (Theorems 4 and 5). For horizontal offset in $[1/30,2]$ and
  large stacks, both distances lie between a uniform positive constant and
  $5.519$. The sign of their difference remains open. The six finite stacks
  sampled in Section 6 give positive differences.
* **Crystallization** (Corollary 1). A step of height $5.519\,k_BT$ in the pair
  potential suffices for FCC order when it is repulsive, and for HCP order when
  it is attractive, at every sufficiently large fixed activity. The previous
  sufficient height was $24.5\,k_BT$, from
  [Three-dimensional crystalline order in a hard-sphere gas with a step potential](https://doi.org/10.5281/zenodo.25737020).

## Calculations

```sh
bash anc/verify.sh
```

This checks the interval bounds used in Theorems 3 and 4. It needs Python 3
with `python-flint` and a C++17 compiler on x86-64, and finishes in under a
minute. The sampling of Section 6 is separate from the proofs and runs with
`bash anc/sampling/run.sh`. See [anc/README.md](anc/README.md) for details.

## Build

```sh
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

## Licenses

[CC BY 4.0 for the article](LICENSE-paper.md) and [Apache 2.0 for the code](LICENSE).
