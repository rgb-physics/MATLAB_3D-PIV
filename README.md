# Sparse 3D PIV API

This folder now has a package entry point for estimating a sparse 3D
displacement field between two microscopy volumes. It accepts arrays and
masks directly, so callers can use their own image reader and segmentation
format.

## Quick start

Add this folder to the MATLAB path once, then call the API:

```matlab
% Add the folder containing the +piv3d package.
addpath('path/to/3D PIV')
% Set the query stride and interrogation half-width in voxels.
result = piv3d.estimateSparse(image1, image2, mask1, mask2, ...
    [12 12 12], 24, 'gaussian');
```

Or run `setup3DPIV` from this folder. It adds only the API root.
See `Examples/syntheticVolumeExample.m` for a self-contained example.

`piv3d.estimateSparse` takes two equal-size, real 3D arrays; masks can be
logical/numeric arrays of the same size, or `[]` to use an all-true mask.
`spacing` is `[row col depth]`; `window` is the half-width of the local
interrogation box; and `method` is `none`, `centroid`, or `gaussian`.
Integer image arrays are converted to double for FFT correlation. The
returned coordinates and vector components use `[x y z] = [col row depth]`;
displacements are in voxels per image pair. Convert them using voxel sizes
and frame interval to obtain physical velocities.

## Masks on a different voxel grid

Pass a struct for each independently sampled mask, and pass the common
intensity grid as the eighth argument. You can mix mask structs with
same-grid arrays or `[]`. If either mask is `[]`, all centers are queried.

```matlab
% Describe both aligned grids in [row column depth] order and a common unit.
imageGrid = struct('VoxelSpacing', [0.4 0.4 1.0], 'Origin', [0 0 0]);
mask1 = struct('Data', coarseMask, 'VoxelSpacing', [0.8 0.8 2.0], ...
    'Origin', [4 8 0]);
result = piv3d.estimateSparse(image1, image2, mask1, sameGridMask2, ...
    [12 12 12], 24, 'gaussian', imageGrid);
```

Use a common physical unit, such as micrometers, and specify both metadata
vectors in `[row, column, depth]` order. Each origin is the physical center
of the first voxel. The grids must have aligned axes. For each intensity-grid
interrogation center, the estimator samples the nearest voxel of each mask
and queries the center if either value is true. Ties go to the higher voxel
index. A mask's extent includes the lower edge and excludes the upper edge,
each half a voxel beyond the outer centers. Centers outside the extent are
false for that mask. Correlation windows and outputs use the intensity grid.

## Layout for contributors

```text
+piv3d/                  Public MATLAB package API
  estimateSparse.m       Main user-facing function
  +internal/              Implementation helpers
Examples/                 Runnable, self-contained user examples
tests/                    Automated API regression tests
```

Lab-specific scripts, compatibility wrappers, retired implementations,
and copied experiments are archived in the sibling folder
`3D PIV - Legacy Archive/` and are not part of this API repository.

Add an external-user example under `Examples/`. Keep it runnable with
synthetic data or a small, redistributable sample, use relative paths, and
show loading, masks, parameter choices, result interpretation, and saving
or visualization. Put MATLAB `matlab.unittest` regression cases under
`tests/`; prioritize known integer shifts, coordinate/sign conventions,
mask exclusion, edge windows, and invalid input dimensions. Do not put
private microscopy data in either folder.

## Provenance and dependency notes

Files with an `AI-WRITTEN` header were authored for this API pass. Files
with an `AI-REFACTORED` header contain the user's existing algorithms with
package-namespace updates; they are not presented as AI-originated
algorithms. The `AI-COPIED` helper is copied from the user's existing
Active Foam code. AI-written compatibility wrappers are kept with the
archived legacy files, not in this repo candidate.

| Code or workflow | Current evidence | Follow-up before public release |
| --- | --- | --- |
| `calc3DPIV_Sparse`, `centeredBoxIndices`, `makeShiftRefVecs`, `shiftRefVecOperator`, `xcorr3fftre` | No third-party attribution in the source headers; matching copies occur in `Active Foam - Backup`. Treated as Rémi's implementation pending author confirmation. | Confirm authorship and add copyright/license metadata. |
| `xcorr3fftSP` | The source says centroid and 3-point Gaussian correction methods were taken from [Marc-3d's QuickPIV](https://github.com/Marc-3d/quickPIV) and cites Pereyra et al. The QuickPIV repository identifies an MIT license. The local implementation is MATLAB code; this review did not establish that source code was copied verbatim. | Preserve the attribution/citation. Review upstream terms before importing any QuickPIV source code. |
| `Run3DPIV_Sparse.m`, `Run3DPIV_SPARSE_MESHES.m` | Headers identify Rémi Boros and say “adapted from Sebastian Streichen, 2024.” | Find the upstream source and its license; these lab-specific scripts are not the public API. |
| `Retired/For Noah/Subpixel-Correlation-Testings-main` | Nested project copy with a README identifying “Subpixel-Correlation-Testings”; its source and license are not established here. | Keep retired and out of the public package until provenance and license are clear. |
| `generateShiftedImageData`, `gaussBlur3DTiff1Axis`, `interp3DTiff`, `orderFileNames` | No external authorship/license identified in their headers; several also occur in the backup velocity-calculation tree. | Confirm authorship; these utilities are not required by the core array API. |

The new sparse API core uses MATLAB FFT and array functions. Its `parfor`
loop can run in serial without Parallel Computing Toolbox; that toolbox
enables parallel execution. Archived file-oriented scripts additionally
use functions such as `tiffreadVolume`, `imresize3`, and `imdilate`, and
some expect Active Foam helpers such as `struct2Mat_sheets` or `mod1b` to be
on the MATLAB path. Those are not dependencies of the new array API.

## Legacy and review scope

The legacy scripts contain experiment-specific drive paths, segmentation
structure assumptions, and plotting/saving steps. The old dense workflow
also called historical algorithms. These files are preserved in
`3D PIV - Legacy Archive/`; none were deleted.

The 3D PIV files copied into `+piv3d/+internal` are the existing core
implementation moved behind a package namespace. `mod1b` was copied from
the existing Active Foam helper so the package does not need the Active
Foam folder on the MATLAB path. The original source copies elsewhere in the
workspace remain in place.

There is not yet a project-level `LICENSE` file. Choose one before
distribution, after reviewing the attributed and archived third-party code.
