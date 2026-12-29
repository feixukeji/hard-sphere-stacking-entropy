# Reproducing the calculations

Run the following commands from this directory. Set `PYTHON` to a Python 3 interpreter and `CXX` to a C++17 compiler if the defaults `python3` and `g++` are unsuitable. The scripts use a temporary directory and remove it on exit.

## Bounds in Sections 3 and 4

```sh
bash verify.sh
```

This requires python-flint and IEEE binary64 arithmetic with round-to-nearest and correctly rounded square roots. The supplied flags disable fast math and contraction. The certificate was run on x86-64.

* `bounds.py` checks the hard-wall constant, the real and complex spectral estimates, and the quadrature error. It writes triples of radius, angular coordinate and weight in native double precision. The weights include the Jacobian.
* `harmonic.cpp` encloses the effective matrices, tests positivity and bounds the weighted sums. Its printed bounds precede the quadrature allowance. A failed check terminates the script with a nonzero status.
* The seven rows printed last correspond to the seven columns of the prefix table. The first five signs of one word and ten positive signs of the other are imposed. All remaining signs are free.

## Finite samples in Section 6

```sh
bash sampling/run.sh
```

This separate calculation uses NumPy. It runs the six simulations with the sample counts and seeds given in the script, and takes several minutes on one core. The program uses a single pseudorandom stream per row. Rounding and library differences may change individual trajectories.

`sample.cpp` records the chain index, product of the two actual signs, then 16 triples of conditional sign averages and mean switch rate. `table.py` uses the two averages from each block. The degree-eight lines give the two distances and their difference, in units of 0.001 per planar site, with estimated standard errors in parentheses. Estimates from direct substitution and degree four are also printed for the constant words of length three at width four. These samples play no role in the bounds.
