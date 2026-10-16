# Documentation of branch feature/gauss-global-correction

Each folder has a LaTeX note (.tex and compiled .pdf).

| folder | commits | content |
|---|---|---|
| `gauss_correction/` | 92035ef, 2d67e92 | Gauss's-law global particle-position correction (Chen & Toth 2019, Sec. 2.3.2), deck keys `GaussCorrection`, `GaussEpsilon`, `GaussGamma`, `GaussMaxShift`, `GaussDiagnostic`; 2D test |
| `divfree_perturbation/` | 58fbbae, fbca682 | `Case = DoubleHarrisDivFree`: why the DoubleHarris perturbation has div B != 0 and keeps it, the divergence-free sech^2 construction, loader interaction, 500-cycle bg3 runs. Figures from `scripts/` (run from that folder) |
| `harris_currents_and_loaders/` | 852ac33, 71d6b5f, aa60464, 7af3864 | Harris species currents in `DoubleHarrisDivFree` (w0 read as drift velocity), the loader sign fix (MaxwellianDoubleGEM, KappaDoubleGEM and the cutoff variants), bg3 init comparison decks and the SuperMUC test (768-rank, VDF-memory, restart and SaveDir findings) |

Note: open point 3 ("drift initialisation") in `divfree_perturbation/` was written before 852ac33; it is
resolved for `DoubleHarrisDivFree` and still holds for `DoubleHarris` (see `harris_currents_and_loaders/`, Sec. 1).

Tests, decks and their scripts are in `../tests/` (one folder per test, named in each note).
