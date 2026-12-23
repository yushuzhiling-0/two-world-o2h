# Numerical checks

From the repository root, run the following with Python and NumPy.

```sh
python checks/check.py
```

The script uses a fixed seed and runs offline. The tested environment used
Python 3.12.16 and NumPy 2.3.5. The script raises an exception if a check
fails. Floating-point tests supplement the proofs and provide no formal
verification or security estimate for a concrete scheme.

- `coefficients` solves the angle equation by bisection and checks the
  sharp linear coefficient, the extremal radii and both sets of weights.
- `gap` evaluates both signs of the matching family. The table uses an
  invariant four-dimensional space, so the column for `g = 2^-44` needs
  no large matrices. For small dimensions the test also builds the full
  address basis and compares the two calculations.
- `shared_test` checks the linear and nonlinear bounds on 600 pairs of
  complex matrix products. In half the examples the support projections
  are chosen to keep the right-hand side small.
- `angle_test` checks the local quadratic estimate and the telescoping
  identity on 600 nonuniform partitions.
- `event_test` checks both one-sided estimates on 600 products of
  supported unitaries with random event angles and partitions.
- `advice_test` uses 64 equally likely nonorthogonal qubit states with
  guessing probability `2/64`. It checks the two isometries, the induced
  measurement, the compressed support norm and the angle estimates in 32
  examples.
- `exception_test` checks the scalar bound on the exceptional event in
  2,000 samples that satisfy the prefix hypotheses.

- The first-layer XOR test checks the ellipse and the strict bound on
  360 random simultaneous eigenspace examples.
- The interpolation test verifies the alternating Lagrange envelope and
  the initial slope for six query counts.

Default absolute and relative tolerances are `1e-10`. The finite-dimension
ratio in the last column is compared with its limit to within `1e-7`
relative error. Last digits can vary with the numerical libraries.
