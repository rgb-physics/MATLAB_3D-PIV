# 3D PIV tests and benchmark results

## MATLAB unit tests

From the package root, run:

```matlab
results = runtests('tests');
assertSuccess(results);
```

The 14 synthetic tests cover integer and fractional translations, all
three correlation methods, coordinate order, clipped edge windows, input
validation, and exact query selection for same-grid, coarser, and offset
masks. The centroid regression checks the sign and magnitude of the
three-sample correction for a known Gaussian fixture.

## Broad parameter sweep

The sweep used two synthetic 32 × 32 × 32 volumes per case and evaluated
only full interior windows with zero search margin.

| Parameter | Values |
| --- | --- |
| Particle diameter (Gaussian diameter parameter, 4σ) | 1, 2, 4 voxels |
| Particles per volume, sampled uniformly | 500, 2,000, 8,000 |
| Window width on each axis | 7, 11, 15 voxels |
| Grid spacing between window centers | 4, 8 voxels |
| Known translations in [row, column, depth] | [0, 0, 0], [0.25, −0.35, 0.45], [1.2, −1.6, 0.55], [2, 2, 2], [3.3, −2.7, 1.4] voxels |
| Random seeds | 1, 2, 3 |

The saved run has 135 volume pairs and 90,990 vector estimates per method.
Mean absolute error (MAE) pools all three components of finite, real
vectors. The within-one-voxel rate uses Euclidean error and counts invalid
vectors as misses.

| Method | Invalid vectors | Component MAE (voxels) | Within one voxel |
| --- | ---: | ---: | ---: |
| Integer peak | 0 | 0.671 | 78.2% |
| Centroid | 1 | 0.639 | 78.0% |
| Gaussian | 13,703 (15.1%) | 0.313 | 75.4% |

At each width, changing spacing moved the within-one-voxel rate by less
than one percentage point for every method. For Gaussian, increasing width
from 7 to 15 voxels raised that rate from about 61% to 97% in this sweep.
The shifts were spatially uniform, so the experiment measured displacement
error rather than resolution of spatially varying flow.
Run the [broad sweep script](../benchmark-results/quickpiv-sweep/runPivParameterSweep.m) from the package root with its folder on the MATLAB path to generate the local CSV.

## QuickPIV Figure 2d zero-margin comparison

The MATLAB correlation kernel was called directly on nonoverlapping
16 × 16 × 16 windows from 100 × 100 × 100 volumes. Each complete block
contained 10 particles with diameter parameter 2. A common displacement
along all three axes swept from 0 to 3.5 voxels in 0.1-voxel steps, with
two MATLAB seeds per level and 15,552 vectors per method.

| Method | Invalid vectors | Component MAE averaged across shift levels (voxels) |
| --- | ---: | ---: |
| Integer peak | 0 | 0.272 |
| Gaussian | 29 (0.19%) | 0.061 |

At a 0.5-voxel shift, Gaussian reduced component MAE from 0.500 to 0.051
voxel with all vectors valid. At 3.5 voxels, MAE was 0.771 for integer
peak and 0.326 for valid Gaussian vectors, with six Gaussian outputs
nonfinite. The CSV reports per-axis MAE and population standard deviation
for finite, real vectors at each shift. The run used MATLAB-generated
particle positions and covers only zero search margin. It does not
establish equivalence to the published curves.
Run the [zero-margin sweep script](../benchmark-results/quickpiv-sweep/runPaperAlignedTranslationSweep.m) with its folder on the MATLAB path to generate the local CSV.
· [QuickPIV evaluation notebook](https://github.com/Marc-3d/quickPIV/blob/Evaluation/src/EvaluationNotebooks/PIV3Devaluation.ipynb)

Invalid benchmark outputs are recorded observations. Their counts and
checkpoints are retained so accuracy can be interpreted alongside the
failure rate.
