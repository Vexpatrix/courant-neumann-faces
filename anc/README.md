# Courant-sharp eigenvalues on tetrahedra with Neumann faces

Keep the files together and run the following command from this directory.

```
python -B verify.py
```

Tested with Python 3.14.2 and NumPy 2.5.5, python-flint 0.9.0, SymPy 1.14.0 and CuPy 14.2.0 for CUDA 12. Keep assertions enabled. A failed comparison raises an exception and a successful run exits with status zero.

The complete mixed classifications use H3, X3, E3 and W3 in the order of Theorem 1. The fully Neumann cases Y3, Z3 and N3 stop at energies 20, 14 and 50 inclusive. Expect 303 levels and 2,503 boxes. The final table gives energies and first indices of equality.

The module mixed.py computes the face bounds and mixed bases. The Neumann enumeration is split between verify.py and neumann.py. The module arithmetic.py also checks the low determinant identities, fixed-line examples, high-energy inequalities, cube cutoffs and the polynomial trial on a cut ball. The 49 integer coefficients run by increasing i and then increasing j with 2i+j at most 12. For the last checks alone run `python -B arithmetic.py`. The last cube pairs are (65, 345) for t = 1 and (50, 240) for t = 4/3. The fixed-line test gives 108 < 109 at E3 energy 125. The main enumeration also checks all 328 boxes at this level and counts them under Grid. At height 1/2 the script checks both that the contact ratio exceeds 0.9016 and that the contact area divided by π is less than 0.595659.

The JSON data give candidate covers. The script reconstructs the spectrum, checks coverage and performs all sign and volume tests. In boxes.json each family and energy key gives a derivative-test flag and a list of rows. Each row gives mesh order, lower and upper coefficient vectors and a previous comparison bound. The recomputed bound must beat the first index. The previous ordinary bound is only a reference and can differ if a valid earlier stopping test succeeds.

The module roots.py handles the lattices and interval constants. The files grid.py and sign.cu implement interpolation, adjacency and component weights. The module walk.py adds derivative tests. Both approaches compare the combined remaining volume with the translated-cell estimate for Y3, Z3 and N3. All 16 Z3 boxes use walk.py. Add `--list` for the family, energy, first index, multiplicity, upper count, sharpness, method and number of boxes.

CuPy compiles sign.cu locally at run time through NVRTC. Supply a compatible CUDA driver, toolkit and NVIDIA GPU. The calculation was tested on a 10 GB GeForce RTX 3080. No stored device arrays, downloaded data, random seed or compiler flags supplied by the reader are necessary.
