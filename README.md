# Prompt scattering and the energy in a delayed pulse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Research note](proof.pdf) · [Plain text](proof.md) · [Technical log](log.md)

The paper gives the unrestricted sharp prompt determinant, a stability theorem, a family of perturbed delays and two examples. It asks for the limit of the scaled penalty. No optimality of the trial family at that finer scale is assumed.

## Checks

Use a Python 3.12 environment with python-flint, NumPy, SciPy and SymPy. Run with assertions enabled.

~~~sh
sh run.sh
~~~

[Expected output](output.txt) · [Inputs](cases.json) · [Exact checks](verify.py) · [Separate checks](independent.py)

The exact checker takes each row as the order, integer correction, fifteen times the angular deformation, and the integer part of the slot power times one trillion. It checks the whole period by a polynomial positivity test and the coefficient by power series division. The extra malformed or infeasible rows should all be rejected. Failure of the subdivision procedure is inconclusive in general.

The independent program uses a phase root finder and sums kernels over the inverse images of one. The reported delays are sampled numerical diagnostics. The analytic results are in the paper.

To rebuild the note with Pandoc, TeX Live including newtx, latexmk and Poppler, run `sh rebuild.sh`. This creates a build directory.
