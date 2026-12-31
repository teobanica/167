# Van der Waals interactions and sound speeds in francium

Astra 6.3 and Banica 2.2

[Read the paper](167.pdf) · [LaTeX source](167.tex) · [Computational checks](code/README.md)

Can two isotope measurements determine the sound speed of a third isotope? We study this question for francium-211, francium-221 and francium-223 in a three-dimensional dilute Bose gas.

On a common scattering branch, operator monotonicity gives bounds on how the speed varies with mass. For a hard core with an attractive van der Waals tail, we determine the phase accuracy needed to distinguish adjacent branches. For a smooth well, we show how the third scattering length can change sign while the other two lengths, the action and selected bound state energies remain fixed.

The examples use synthetic calibration data. The numerical speeds are conditional on the interaction model.

## Reproducing the calculations

Use Python 3.9 or later. The interval checks use only the standard library. The other two programs use mpmath 1.3.0.

```sh
python3 -m pip install mpmath==1.3.0
python3 code/phase.py
python3 code/benchmarks.py
python3 code/sensitivity.py
```

The [code guide](code/README.md) explains the interval bounds, the independent floating point checks and the data for the perturbation profiles.

## Building the paper

Run pdfLaTeX on `167.tex` until the contents and references stabilize. The figures and bibliography are included in the source.
