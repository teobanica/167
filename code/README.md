# Van der Waals interactions and sound speeds in francium

Run the following commands from this directory with Python 3.9 or later.

    python3 phase.py
    python3 benchmarks.py
    python3 sensitivity.py

The second and third scripts use mpmath (tested with version 1.3.0). If needed, install it in your Python environment with the following command.

    python3 -m pip install mpmath==1.3.0

## What the scripts check

* phase.py uses only the Python standard library. Integer interval arithmetic and explicit remainder bounds certify the numerical enclosures in sections 5 and 6. The checks include the branch used for the divided differences in section 2, the phase resolution threshold, compatible branches, endpoints of the extrapolated speed interval and the tolerance for independent phase errors.
* benchmarks.py performs supplementary floating point checks of the smooth and hard core formulas, the tail estimates, the matrix of divided differences and the product law. It uses special functions to recompute the phase threshold and both neighboring poles independently. The probability check uses deterministic quadrature.
* sensitivity.py computes the first-order costs in section 10 in units of the inner turning radius. It evaluates the radial solutions via Kummer functions. The least root mean square profile comes from a Gram system. For the least peak profile, the program refines candidate coefficients by a Newton step and checks the signed moments on the intervals between switches. To print the data for the profile figure as well, run python3 sensitivity.py --profiles.

Only the first script uses rigorous interval bounds. Each script raises an exception if a numerical check fails.

## Interpretation

The input intervals of 396 to 404 Bohr radii for francium-211 and 61 to 63 Bohr radii for francium-221 are synthetic. Speeds are in millimeters per second at a number density of 10^14 atoms per cubic centimeter. The numerical bounds are conditional on the specified models and constants. They do not constitute measurements of francium or account for all physical uncertainties. The separate sensitivity example uses a smooth potential at a zero of the francium-223 scattering length. Its coefficients describe infinitesimal relative changes of that potential.
