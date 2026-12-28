# `code/coupling/`

Shared preparation steps. They match every EEG movement cycle to the same cycle
in the experiment data, so that brain power and tracking error can be compared
cycle by cycle.

**No result of the paper is computed in this folder.** Figure 5 is computed and
drawn in `code/figures/`, and the trial-level model in `code/lmm21/`. Both use the
files here.

## The files

| File | What it does |
|---|---|
| `build_epoch_pairing.m` | finds which EEG cycle is which cycle in the experiment data |
| `build_warped_tracking_error.m` | puts the tracking error on the same 0 to 100% cycle axis as the EEG |
| `load_cluster_power.m` | reads the single-cycle power of one brain cluster, for `lmm21/` |
| `read_cycle_axis.m` | reads the cycle axis from a time-frequency file |
| `ensure_coupling_inputs.m` | runs the steps above, or loads their stored results |
| `check_coupling_paths.m` | checks that the data folders hold the expected files |
| `coupling_config.m` | the settings and folders |
| `checks/epoch_pairing_check.m` | tests the match and prints the evidence |

## Who uses them

| Script | For |
|---|---|
| `figures/run_figure5.m` | the match and the tracking error, to build the cycle-level data behind Figure 5. It reads the power itself |
| `figures/run_figure5_timelock.m`, `figures/run_figure5_timelock_cycleshift.m` | the settings only, for the Figure 5 statistics |
| `figures/run_figureS_startup.m` | the tracking error of the first cycles of a trial |
| `lmm21/build_lmm21_features.m` | the match and the power, for the features of the trial-level model |

`code/README.md` lists the four Figure 5 scripts in the order they run.

## Why the cycles have to be matched

The EEG and the experiment data were cleaned separately, so each lost different
cycles, and neither file says which cycle of the other it belongs to. Row 100 of
one is not row 100 of the other.

Every EEG cycle keeps the index of the event that started it. That event has a
time in the original recording, and the matching experiment cycle is the one that
starts closest to that time. `build_epoch_pairing` returns the time difference of
every match, and `epoch_pairing_check` prints these differences, so the match can
be checked.

The match does not depend on the brain cluster, so one map serves all of them.

## Why the tracking error is warped

Movement cycles differ in length, so the EEG was stretched to a common cycle, with
the change from flexion to extension at one fixed point. The tracking error is
stretched to that same point, which is read from the time-frequency files. A given
percentage of the cycle then means the same moment of the movement in both signals.

## Stored results

| File in `data/derived` | Holds |
|---|---|
| `epoch_pairing_map.mat` | the match between EEG and experiment cycles |
| `tracking_error_warped.mat` | the tracking error on the EEG cycle axis |

Both are in the repository, so the steps only run again if you ask for it, or if
the stored error is on a different cycle axis from the EEG. Rebuilding needs the
epoched experiment data, the STUDY files and the `.icatimef` files, and EEGLAB for
the match. `code/README.md` says where these come from.

To check the match, open `checks/epoch_pairing_check.m` and press Run. It reads the
time-frequency files, so it needs them on disk.

## Other files in `checks/`

`tracking_error_within_trial.m` looks at the tracking error over the cycles of a
trial. `figures/run_figureS_startup.m` was made from it.

`figure5a_per_participant.m`, `figure5_error_sorting.m` and
`figure5_phase_crosscorr.m` are checks made while Figure 5 was being developed. The
paper does not use them.

## The earlier analysis

This folder used to hold a cross-correlation of power and tracking error that is
not in the paper. It is now in `code/archive/coupling/`.
