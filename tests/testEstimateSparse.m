function tests = testEstimateSparse
% TESTESTIMATESPARSE Check sparse PIV displacement and mask-grid behavior.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
% Create an asymmetric uint16 pattern with a prescribed [row column depth] shift.
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
image = zeros(12, 12, 12, 'uint16');
image(6, 6, 6) = 100;
image(5, 6, 6) = 30;
image(6, 7, 7) = 20;
testCase.TestData.Image1 = image;
testCase.TestData.Image2 = circshift(image, [1 -2 2]);
testCase.TestData.Grid = struct('VoxelSpacing', [2 3 4], 'Origin', [10 20 30]);
end

function testSameGridKnownShift(testCase)
% Check numeric mask membership, XYZ component signs, and full-grid placement.
mask = zeros(12, 12, 12, 'uint8');
mask(6, 6, 6) = 2;
mask(7, 6, 6) = 1;
result = estimate(testCase, mask, false(size(mask)));
verifyEqual(testCase, result.validCenterCoordinatesXYZ, [6 6 6]);
verifyEqual(testCase, result.shiftsXYZ, [-2 1 2]);
verifyEqual(testCase, result.queryGridSize, [3 3 3]);
expected = zeros(27, 3);
% The central query is row 14 in the linearized 3-by-3-by-3 grid.
expected(14, :) = [-2 1 2];
verifyEqual(testCase, result.allShifts, expected);
end

function testEmptyMaskSelectsEntireGrid(testCase)
% Check that an empty mask selects every center in MATLAB grid order.
axisCenters = [2 6 10];
[rows, cols, depths] = ndgrid(axisCenters);
expected = [cols(:) rows(:) depths(:)];
result = estimate(testCase, false(12, 12, 12), []);
verifyEqual(testCase, result.centerCoordinatesXYZ, expected);
verifyEqual(testCase, result.validCenterCoordinatesXYZ, expected);
verifyEqual(testCase, result.shiftsXYZ(14, :), [-2 1 2]);
end

function testCoarserAnisotropicMask(testCase)
% Check sampling of one coarse foreground voxel using axis-specific spacing.
data = false(2, 2, 2);
data(2, 1, 2) = true;
mask = struct('Data', data, 'VoxelSpacing', [12; 18; 24], 'Origin', [12; 23; 34]);
result = estimate(testCase, mask, false(12, 12, 12), testCase.TestData.Grid);
verifyEqual(testCase, result.validCenterCoordinatesXYZ, ...
    [2 6 6; 2 10 6; 2 6 10; 2 10 10]);
end

function testOffsetMaskAndOrRule(testCase)
% Check each offset mask separately and count their shared center once in the union.
grid = testCase.TestData.Grid;
crop = struct('Data', [true; true], 'VoxelSpacing', [8 12 16], ...
    'Origin', [16 35 50]);
second = struct('Data', true(1, 1, 2), 'VoxelSpacing', [8 12 16], ...
    'Origin', [20 35 50]);

cropOnly = estimate(testCase, crop, false(12, 12, 12), grid);
verifyEqual(testCase, cropOnly.validCenterCoordinatesXYZ, [6 2 6; 6 6 6]);
secondOnly = estimate(testCase, false(12, 12, 12), second, grid);
verifyEqual(testCase, secondOnly.validCenterCoordinatesXYZ, [6 6 6; 6 6 10]);

result = estimate(testCase, crop, second, grid);
verifyEqual(testCase, result.validCenterCoordinatesXYZ, ...
    [6 2 6; 6 6 6; 6 6 10]);
verifyEqual(testCase, result.shiftsXYZ(2, :), [-2 1 2]);
end

function testEntireMaskOutsideImage(testCase)
% Check that out-of-extent sampling leaves selected rows empty and full rows zero.
mask = struct('Data', true, 'VoxelSpacing', [2 3 4], 'Origin', [100 200 300]);
result = estimate(testCase, mask, false(12, 12, 12), testCase.TestData.Grid);
verifySize(testCase, result.validCenterCoordinatesXYZ, [0 3]);
verifyEqual(testCase, result.allShifts, zeros(27, 3));
end

function testRejectsUnregisteredMask(testCase)
% Reject a wrong-size array mask and a mask struct without image-grid metadata.
blank = false(12, 12, 12);
verifyError(testCase, @() estimate(testCase, true(2, 2, 2), blank), ...
    'piv3d:estimateSparse:InvalidMask');
mask = struct('Data', true, 'VoxelSpacing', [2 3 4], 'Origin', [10 20 30]);
verifyError(testCase, @() estimate(testCase, mask, blank), ...
    'piv3d:estimateSparse:MissingImageGrid');
end

function testRejectsMismatchedImages(testCase)
% Reject image pairs with different array sizes before correlation.
image = testCase.TestData.Image1;
verifyError(testCase, @() piv3d.estimateSparse(image, image(:, :, 1:2), ...
    [], [], [4 4 4], 4), 'piv3d:estimateSparse:ImageSizeMismatch');
end

function result = estimate(testCase, mask1, mask2, varargin)
% Use integer-peak mode to isolate coordinate and membership behavior.
result = piv3d.estimateSparse(testCase.TestData.Image1, ...
    testCase.TestData.Image2, mask1, mask2, [4 4 4], 4, 'none', varargin{:});
end
