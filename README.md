# RMAR1 manuscript reproduction · v1.0

This MATLAB package regenerates the 20 PDFs used in Figures 3–18 of the RMAR1 manuscript, along with the paired RMAR1/RMGLS runtime tables for LYAP, NPDE, and SACE.

If you use RMAR1 for your research, please kindly cite the following paper:

> Porcelli, M., Riccietti, E., Sutti, M., [RMAR1: A Riemannian Multilevel Adaptive Regularization Method with application to fixed-rank problems](https://arxiv.org/abs/2611.39016v1), Tech. report (submitted), November 2026.

## Setup

1. Install MATLAB. The reproduction workflows were developed with MATLAB R2025a.
2. Download **Manopt 8.0** and extract the ZIP outside the release folder. Select the outer directory that directly contains both `manopt_version.m` and the `manopt/` toolbox subfolder. The outer directory may also be named `manopt`. [Manopt downloads](https://www.manopt.org/downloads.html)

   ```text
   manopt/                  ← select this directory
     manopt_version.m
     manopt/
   ```

3. In MATLAB, set the Current Folder to the release directory that contains `reproduceRMAR1Manuscript.m`. Confirm that `isfile( 'reproduceRMAR1Manuscript.m' )` returns `1` in the Command Window.
4. In the Command Window, run the following and choose the Manopt directory from step 2. `setupRMLARPath` checks the folder and toolbox version before any experiments run.

   ```matlab
   manoptRoot = uigetdir( pwd, 'Select the folder containing manopt_version.m' );
   assert( ischar( manoptRoot ), 'Select the extracted Manopt 8.0 folder.' );
   setupRMLARPath( [], manoptRoot );
   ```

   If Manopt 8.0 is already on the MATLAB path, replace the first two lines with `manoptRoot = [];`.

5. Once setup succeeds, run all figures and runtime tables with the following command.

   ```matlab
   outputs = reproduceRMAR1Manuscript( manoptRoot );
   ```

### Enter the paths manually on Linux or Windows

You can use the appropriate block below in place of steps 3 and 4. Replace the example paths with the actual locations of the release and the extracted Manopt directory. Then run step 5.

**Linux** uses absolute paths beginning with `/`, such as `/home/yourname/...`.

```matlab
cd( '/home/yourname/Dropbox/RMAR1_release_v1.0' );
manoptRoot = '/home/yourname/Dropbox/manopt';
setupRMLARPath( [], manoptRoot );
```

**Windows** uses drive letters for local paths. MATLAB accepts forward slashes in these paths.

```matlab
cd( 'C:/Users/yourname/Dropbox/RMAR1_release_v1.0' );
manoptRoot = 'C:/Users/yourname/Dropbox/manopt';
setupRMLARPath( [], manoptRoot );
```

### If MATLAB reports a path error

- **Unrecognized variable `manoptRoot`.** Run the assignment in step 4 in your current MATLAB session.
- **`reproduceRMAR1Manuscript` is not found.** Run `pwd` in MATLAB and use `cd` to switch to the directory that holds `reproduceRMAR1Manuscript.m`.
- **Specify the extracted Manopt 8.0 folder.** Check that `isfile( fullfile( manoptRoot, 'manopt_version.m' ) )` and `isfolder( fullfile( manoptRoot, 'manopt' ) )` both return `1`. Re-select the outer folder from step 2 if either check returns `0`.

## Run a subset

```matlab
outputs = reproduceRMAR1Manuscript( manoptRoot, 'figures' );
```

| Group | Recreates |
| --- | --- |
| `convergence` | Figures 3–4. Convergence histories and dual-axis singular values for LYAP and NPDE at rank 5 and SACE at rank 2. |
| `mesh` | Figures 5–12. Gradient histories for LYAP and NPDE at ranks 2 and 6 on finest levels 10–14, including the Taylor fallback experiments. |
| `comparison` | Figures 13–16. RAR1 and RMAR1 histories against iterations and measured wall time for LYAP and NPDE. |
| `rank` | Figures 17–18. Rank-adaptive error histories for LYAP and NPDE. |
| `figures` | All four figure groups. |
| `runtime` | Paired RMAR1/RMGLS benchmark for LYAP, NPDE, and SACE. |

The runtime benchmark uses rank 5, coarsest level 4, one computational thread, two warmups per method and level, and six timed runs per method and level. The default finest levels follow the archived benchmark coverage, with levels 10–16 for LYAP and NPDE and 10–13 for SACE. NPDE uses the cubic model with `lambda = 10`. SACE uses `epsilon = 0.02` and zero forcing. For a smaller benchmark, run the following after setup:

```matlab
setupRMLARPath( [], manoptRoot );
runtime = runRMAR1RuntimeTable( [], struct( 'finest_level', 5, ...
    'num_runs', 1, 'warmups_per_method', 0 ) );
```

## Generated files

The cubic problem uses the name `NPDE` in MATLAB, plot labels, table labels, and saved filenames.

- `plots/` holds the manuscript PDFs.
- `results/` holds computed histories, individual benchmark timings, and summaries.
- `reference_solutions/` holds the reference solutions computed on demand.
- `tables/RMAR1_runtime_tables.tex` contains the three LaTeX runtime tables. The table source uses `amsmath` and `booktabs`.

The rank-adaptivity workflow computes its full-space LYAP reference with a discrete sine transform and its full-space NPDE reference with preconditioned Manopt trust regions.

All four output directories start empty. The drivers create them as needed in a fresh Git checkout. To start over, use a fresh checkout. The largest grids and the rank-adaptivity studies can take substantial time and memory. Wall times and the onset of precision-limited behavior can vary with hardware and MATLAB version.

## Third-party code

- `manopt_adapters/arc_modified.m` and `manopt_adapters/fixedrankembeddedfactory_modified.m` are adaptations of Manopt routines. The source headers retain the original author and contributor notices. Manopt is distributed under GPL version 3 or later. [Manopt license and credits](https://www.manopt.org/about.html)
- The RMGLS baseline uses selected routines from Marco Sutti and Bart Vandereycken, *Riemannian multigrid line search for low-rank problems*, SIAM Journal on Scientific Computing 43(3), A1803–A1831 (2021). The upstream package credits Zaiwen Wen's MGLS for `X_plus_Y` and `ddotXY`, and Manopt for the original Goldstein line search. [RMGLS paper](https://doi.org/10.1137/20M1337430)
- [COPYING.txt](COPYING.txt) contains the GPL version 3 text for the GPL-derived files. [LICENSE-kr.txt](LICENSE-kr.txt) contains Laurent Sorber's notice for the Khatri–Rao product implementation.
