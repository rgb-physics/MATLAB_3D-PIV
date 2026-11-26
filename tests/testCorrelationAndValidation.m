function tests = testCorrelationAndValidation
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
end

function testGaussianDefaultAndFractionalShift(testCase)
[image1, image2, mask, expected] = fractionalPair();
defaultResult = piv3d.estimateSparse(image1, image2, mask, mask, [20 20 20], 8);
explicitResult = piv3d.estimateSparse(image1, image2, mask, mask, ...
    [20 20 20], 8, 'GAUSSIAN');
verifyEqual(testCase, defaultResult, explicitResult);
verifyEqual(testCase, defaultResult.method, 'gaussian');
verifyEqual(testCase, defaultResult.validCenterCoordinatesXYZ, [10 10 10]);
verifyEqual(testCase, defaultResult.shiftsXYZ, expected, 'AbsTol', 0.01);
end

function testCentroidIntegerShift(testCase)
[image1, ~, mask] = fractionalPair();
image2 = circshift(image1, [1 -2 2]);
result = piv3d.estimateSparse(image1, image2, mask, mask, ...
    [20 20 20], 8, "centroid");
verifyEqual(testCase, result.method, 'centroid');
verifyEqual(testCase, result.shiftsXYZ, [-2 1 2], 'AbsTol', 0.01);
end

function testCentroidFractionalCorrectionSign(testCase)
[image1, image2, mask, shiftXYZ] = fractionalPair();
result = piv3d.estimateSparse(image1, image2, mask, mask, ...
    [20 20 20], 8, 'centroid');

% An ideal correlation of two Gaussians has twice the input variance.
% Evaluate its three lag samples in physical displacement order.
sigma = 1.2;
left = exp(-(-1 - shiftXYZ).^2 / (4*sigma^2));
peak = exp(-shiftXYZ.^2 / (4*sigma^2));
right = exp(-(1 - shiftXYZ).^2 / (4*sigma^2));
expected = (right - left) ./ (left + peak + right);
verifyEqual(testCase, result.shiftsXYZ, expected, 'AbsTol', 1e-6);
end

function testKnownShiftAtClippedEdge(testCase)
image1 = zeros(11, 14, 9);
image1(2, 3, 2) = 1;
image1(2, 2, 2) = 0.2;
image2 = circshift(image1, [1 -1 1]);
mask = false(size(image1));
mask(2, 2, 2) = true;
result = piv3d.estimateSparse(image1, image2, mask, mask, [4 5 3], 3, 'none');
verifyEqual(testCase, result.queryGridSize, [3 3 3]);
verifyEqual(testCase, result.validCenterCoordinatesXYZ, [2 2 2]);
verifyEqual(testCase, result.shiftsXYZ, [-1 1 1]);
end

function testRejectsTwoDimensionalImages(testCase)
image = zeros(8, 8);
verifyError(testCase, @() piv3d.estimateSparse(image, image, [], [], [2 2 2], 2), ...
    'piv3d:estimateSparse:ImagesMustBe3D');
end

function testRejectsInvalidSpacingWindowAndMethod(testCase)
image = zeros(8, 8, 8);
verifyError(testCase, @() piv3d.estimateSparse(image, image, [], [], [2 0 2], 2), ...
    'MATLAB:estimateSparse:expectedPositive');
verifyError(testCase, @() piv3d.estimateSparse(image, image, [], [], [2 2 2], 1.5), ...
    'MATLAB:estimateSparse:expectedInteger');
verifyError(testCase, @() piv3d.estimateSparse(image, image, [], [], [2 2 2], 2, 'linear'), ...
    'piv3d:estimateSparse:InvalidMethod');
end

function testRejectsInvalidGridMetadata(testCase)
image = zeros(8, 8, 8);
grid = struct('VoxelSpacing', [1 1 1], 'Origin', [0 0 0]);
mask = struct('Data', true, 'VoxelSpacing', [1 1 1], 'Origin', [0 NaN 0]);
verifyError(testCase, @() piv3d.estimateSparse(image, image, mask, [], ...
    [2 2 2], 2, 'none', grid), 'MATLAB:estimateSparse:expectedFinite');
verifyError(testCase, @() piv3d.estimateSparse(image, image, mask, [], ...
    [2 2 2], 2, 'none', rmfield(grid, 'Origin')), 'piv3d:estimateSparse:InvalidGrid');
end

function [image1, image2, mask, shiftXYZ] = fractionalPair()
[rows, cols, depths] = ndgrid(1:20);
shift = [0.35 -0.45 0.25];
sigma = 1.2;
image1 = exp(-((rows-10).^2 + (cols-10).^2 + (depths-10).^2) / (2*sigma^2));
image2 = exp(-((rows-10-shift(1)).^2 + (cols-10-shift(2)).^2 + ...
    (depths-10-shift(3)).^2) / (2*sigma^2));
mask = false(size(image1));
mask(10, 10, 10) = true;
shiftXYZ = shift([2 1 3]);
end
