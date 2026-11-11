# Results QC

Checks only the Results claims that a PI or reviewer has commented on. Each
number quoted in the manuscript is recomputed from the shipped derived data
(`data/derived/`) and compared with the value in the text.

## Files

| File | Role |
|---|---|
| `results_claims.csv` | One row per number in the manuscript text that is under review |
| `check_results_claims.m` | Runs the checks and prints PASS / FAIL per row; log goes to `docs/qc/` |
| `checks/qc_*.m` | One function per topic; recomputes values independently of the main analysis scripts |
| `python/qc_*.py` | Optional second implementation in Python (h5py, scipy, pingouin, statsmodels) |

## How to run

```matlab
check_results_claims          % all claims
check_results_claims('TE')    % only claims whose id starts with TE
```

## Columns of results_claims.csv

- `id`: claim group + number, e.g. `TE-03` (TE = tracking error)
- `quantity`: field name returned by the check function
- `relation`: `eq` (manuscript value equals the computed value rounded to `decimals`), `le`, `lt`
- `manuscript`: the value as written in the text
- `check`: name of the check function in `checks/`

## Comment log

| ID | Raised by | Date | Comment | Verdict | Action |
|---|---|---|---|---|---|
| TE | PI (M. Sharbafi) | 2026-10-22 | Don't report values for non-significant changes, or report Low to High too; Low to High not being significant is strange, double check | All numbers reproduce. Low to High: raw p = 0.030, Holm p = 0.060 (larger between-participant spread, dz 0.65 vs 0.83; Holm doubles the second-smallest p). Count higher under High is 10/14, not 11/14 | No change to the text (decided 2026-11-11 after checking the data with the PI): Low to High is not reported, since its non-significance reflects less consistent differences across participants (dz 0.65 vs 0.83). Cluster p < 0.001 confirmed (0.0002, floor of 5000 permutations, seed 21) |
