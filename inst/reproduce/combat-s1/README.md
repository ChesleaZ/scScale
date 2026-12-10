# Raw-data reconstruction for COMBAT Figure S1

The installed `combat_s1` dataset contains frozen spectra and calibration measurements, allowing the RMT fits to run offline. To rebuild these measurements from raw counts, provide the original COMBAT-CITESeq-DATA.h5ad (raw layer, original observation and feature ordering):

```
python prepare.py --source /path/to/COMBAT-CITESeq-DATA.h5ad --output /path/to/new-output
```

Dependencies: Python, anndata, NumPy, pandas, SciPy. The original experiment used NumPy default_rng binomial draws, not R binomial draws. Keep the fixed source ordering to reproduce those draws. The script fixes donor H00067/sample H00067-Ha001E-PBGa, the 4,000-cell seed 20261028, all-RNA normalization, the bundled 2,000 gene identities, thinning seeds 20261027 + round(rate*1000)*10 + replicate, and ten full-depth loading directions. There are three draws below full depth and one full-depth endpoint. A completed existing output is reused; use a fresh output directory for a new run. No T-cell analysis or S2 reproduction is included.

`prepare_original.py` preserves the historical lab script; use portable `prepare.py` outside the lab. Generated clinical metadata are deliberately omitted from the portable script. Source cell indices are retained for auditing. Refit the generated spectra with `scscale_fit(..., input="eigenvalues", n=4000, p=2000, mp_max_iter=300, mp_grid_n=20000, fit_umi=FALSE)` and component measurements with `scscale_spike_calibrate()`.

The installed example verifies numerical fit reproduction from frozen inputs. Raw-count reconstruction requires access to the source dataset and is not executed by the package test suite. Floating-point eigensolvers can differ slightly; compare with explicit tolerances rather than file-byte equality.
