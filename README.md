# Real-Valued Realizability of Stationary Ordinal Laws

Supplementary computational material accompanying the manuscript **“Real-Valued Realizability of Stationary Ordinal Laws”** by Francisco O. Redelico, submitted to the *European Journal of Combinatorics*.

The repository provides the exact finite computations used for the computer-assisted results in the manuscript. All computations use integer and rational arithmetic; no floating-point arithmetic or randomized search is required.

## Main contents

- `ordinal_realizability_cert.py` — constructs and verifies rational order-three realizations.
- `m4_vertex_classification.py` — enumerates the 160 labeled simple cycles of `Ov(4)`, applies the phase-comparison acyclicity criterion, independently checks circular-word realizations, and computes symmetry orbits.
- `m4_all_vertices.csv` — complete classification of all 160 order-four extreme cycles, including realizability and symmetry-orbit identifiers.
- `m4_classification_report.txt` — compact report of the order-four enumeration and the nine symmetry classes.
- `higher_order_extreme_family.py` — verifies the explicit family `w^(m) = (1,2,...,m-2,m,m-1)` for finite orders.
- `referee_independent_checks.py` — independent audit implementation of the principal finite checks.
- `verification_logs/` — saved outputs from the verification runs used to prepare the submission package.

## Reproducing the checks

Python 3 and the Python standard library are sufficient.

```bash
python ordinal_realizability_cert.py
python m4_vertex_classification.py
python higher_order_extreme_family.py
python referee_independent_checks.py
```

The order-four computation should recover:

- 160 labeled simple cycles of `Ov(4)`;
- 30 real-valued realizable extreme laws;
- 9 symmetry orbits under time reversal and amplitude inversion.

The realizable cycles occur with periods 4, 5, and 6, with counts 4, 6, and 20 respectively.

## Purpose of this repository

This repository is provided to make the computer-assisted portions of the manuscript directly inspectable and reproducible during peer review. The analytic results in the paper do not depend on floating-point computation or randomized numerical search.

## Author

Francisco O. Redelico

Instituto de Medicina Traslacional e Ingeniería Biomédica (IMTIB), CONICET–Hospital Italiano de Buenos Aires–Universidad Hospital Italiano de Buenos Aires; Departamento de Ciencia y Tecnología, Universidad Nacional de Quilmes, Argentina.

## Repository

https://github.com/FranciscoX78/stationary-ordinal-realizability
