# Model-specific mathematical checks

`verify_mathematics.py` is the original synthetic/symbolic checker for the common-voltage determinant and quotient/transverse factorization, signed pole-count correction, cap polynomial/Hessian identities, projected-family identities and isolated network. It uses synthetic exact examples, not raw PV data.

`isolated_network_symbolic.py` extracts only the exact symbolic section of the D3R1 analytical audit. For the symmetric isolated two-shunt three-phase model, terminal current can agree while internal common means produce a phase-referenced voltage error. The four balanced states and two common modes are explicitly separated; unequal phase parameters invalidate the same invariance. No native MAT, proprietary model, or measured voltage is included.

Run with Python and SymPy, with assertions enabled:

```sh
python verify_mathematics.py
python isolated_network_symbolic.py
```

These small checks complement the model-specific derivations; they do not establish general matrix-theory priority, exact numerical pole enclosures, native feedback or an independently regenerated plant trajectory.
