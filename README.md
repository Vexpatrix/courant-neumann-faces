# Courant-sharp eigenvalues on tetrahedra with Neumann faces

**Daniel Duncan** · Independent Researcher · ORCID [0009-0007-4983-5980](https://orcid.org/0009-0007-4983-5980) · [Research website](https://danielduncanresearch.com/)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25402781.svg)](https://doi.org/10.5281/zenodo.25402781) · [CC BY 4.0](LICENSE)

**Keywords** · Nodal domains, Mixed boundary conditions, Neumann Laplacian, Weyl alcoves, Mixed area, Courant-sharp eigenvalues, Spectral geometry, Laplacian eigenvalues, Courant's nodal domain theorem, Faber-Krahn inequality, Pleijel's theorem

[Paper (PDF)](courant-neumann-faces.pdf) · [LaTeX source](courant-neumann-faces.tex) · [Verification files](anc/README.md)

## Abstract

On an ordered cube in three dimensions put Neumann conditions on the two faces where coordinates agree and Dirichlet conditions on the ends. Precisely the first three eigenvalues are Courant-sharp. I give complete lists for all four mixed reflection problems with one or two Neumann faces on irreducible crystallographic tetrahedra. For the three wholly Neumann problems I obtain finite lists through specified energies. The main estimate counts sign regions on a face by combining a mixed-area bound for critical points with the winding of the gradient. On the ordinary Neumann cube of side π it excludes every energy above 50.

## Main results

Number the eigenvalues from one with multiplicity, including zero when it occurs. A level is Courant-sharp if some real eigenfunction has as many nodal domains as the first index of the level.

**Theorem 1.** Write C for 0 &lt; θ₃ &lt; θ₂ &lt; θ₁ &lt; π. The ends are θ₃ = 0 and θ₁ = π. The other two faces are the order faces. For B replace θ₁ &lt; π by θ₁ + θ₂ &lt; 2π.

Put Dirichlet conditions on the unlisted faces. The four lists are complete.

| Problem | Alcove | Neumann faces | Sharp indices | Sharp energies |
| --- | --- | --- | --- | --- |
| H | C | Lower end | 1, 2 | 35/4, 59/4 |
| X | B | θ₃ = 0 | 1, 2 | 5, 35/4 |
| E₀ | C | Both ends | 1, 2 | 5, 10 |
| W | C | Both order faces | 1, 2, 3 | 3, 6, 9 |

**Theorem 2.** Put Neumann conditions on every face. For A take four decreasing angles of sum zero with spread less than 2π. The lists are complete through the indicated energies, including the endpoints.

| Alcove | Energy at most | Indices through | Sharp indices | Sharp energies |
| --- | --- | --- | --- | --- |
| A | 20 | 59 | 1, 2, 5 | 0, 3/4, 2 |
| B | 14 | 24 | 1, 2, 4 | 0, 3/4, 2 |
| C | 50 | 61 | 1, 2, 3, 4 | 0, 1, 2, 3 |

**Proposition 1.** On the ordinary Neumann cube of side π every Courant-sharp eigenvalue is at most 50. At energy N ≥ 2 the number ν of nodal domains satisfies

ν ≤ N<sup>3/2</sup>/π + πN/2 + 8⌊√N⌋ + 2/3.

**Proposition 2.** On the A<sub>n−1</sub> alcove write z for the sum of n unit phases of product one. For n = 2, 3, 4 the numbers of nodal domains of |z|² − n are 3, 4, 5 respectively. For |z|² − 1 they are 3, 4, 2. Both counts are two for every n ≥ 5.

## Reproducing the verification

The checks ran with Python 3.14.2 and assertions enabled. The full calculation needs a compatible NVIDIA driver and GPU and the CUDA 12 toolkit. CuPy compiles `sign.cu` with NVRTC. The tests ran on a GeForce RTX 3080 with 10 GB of memory. The JSON files supply candidate covers. The program checks coverage and recomputes the sign and volume bounds. Start at the repository root.

~~~sh
python -m pip install numpy==2.5.5 python-flint==0.9.0 sympy==1.14.0 cupy-cuda12x==14.2.0
cd anc
python -B verify.py
~~~

A successful run ends with

~~~text
total 303 2503
~~~

The two numbers count levels and coefficient boxes. H3, X3, E3 and W3 refer to the four rows of Theorem 1. Y3, Z3 and N3 refer to the three rows of Theorem 2. Run `python -B arithmetic.py` from `anc` for the separate arithmetic checks, including the cutoffs for the ordinary cube.

## Building the paper

Run pdfLaTeX twice from the repository root. The deposited PDF was built with pdfTeX 1.40.28.

~~~sh
pdflatex -no-shell-escape -halt-on-error courant-neumann-faces.tex
pdflatex -no-shell-escape -halt-on-error courant-neumann-faces.tex
~~~

## Repository contents

| File | Contents |
| --- | --- |
| [courant-neumann-faces.pdf](courant-neumann-faces.pdf) · [courant-neumann-faces.tex](courant-neumann-faces.tex) | Deposited manuscript and complete LaTeX source |
| [anc/README.md](anc/README.md) | Verification instructions and dependencies |
| [verify.py](anc/verify.py) | Level counts and checks of coverage, signs and volumes for the seven problems |
| [roots.py](anc/roots.py) | Weight lattices, orbit sums and interval constants |
| [grid.py](anc/grid.py) | Interpolation, adjacency and component volumes |
| [sign.cu](anc/sign.cu) | CUDA sign tests compiled locally by CuPy |
| [walk.py](anc/walk.py) | Derivative tests on the mesh |
| [boxes.json](anc/boxes.json) | Coefficient boxes whose coverage and bounds are checked on replay |
| [mixed.py](anc/mixed.py) | Mixed boundary conditions, bases and face bounds |
| [neumann.py](anc/neumann.py) | Spectra and bases for the Neumann alcoves A and B |
| [arithmetic.py](anc/arithmetic.py) | Determinant identities, fixed lines, cube cutoffs and the comparison on a cut ball |

## Citation

Cite the [Zenodo version of the manuscript](https://doi.org/10.5281/zenodo.25402781).

~~~bibtex
@misc{duncan2026courantneumannfaces,
  author       = {Duncan, Daniel},
  title        = {{Courant-sharp eigenvalues on tetrahedra with Neumann faces}},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25402781},
  url          = {https://doi.org/10.5281/zenodo.25402781},
  keywords     = {Nodal domains, Mixed boundary conditions, Neumann Laplacian, Weyl alcoves, Mixed area, Courant-sharp eigenvalues, Spectral geometry, Laplacian eigenvalues, Courant's nodal domain theorem, Faber-Krahn inequality, Pleijel's theorem},
  copyright    = {Creative Commons Attribution 4.0 International}
}
~~~

## Related work by the author

- [Courant-sharp eigenvalues on reflection triangles](https://github.com/Vexpatrix/courant-reflection-triangles)
- [Courant-sharp eigenvalues on square flat tori](https://github.com/Vexpatrix/courant-flat-tori)
- [Courant-sharp Dirichlet eigenvalues on Weyl alcoves in dimensions three and four](https://github.com/Vexpatrix/courant-dirichlet-alcoves)
- [Courant-sharp eigenvalues of the Dirichlet cube](https://github.com/Vexpatrix/courant-dirichlet-cubes)
