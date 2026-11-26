function result = estimateSparse(image1, image2, mask1, mask2, spacing, window, method, imageGrid)
%ESTIMATESPARSE Estimate sparse 3-D displacement between two image volumes.
% Inputs:
%   image1, image2  Real numeric 3-D arrays on the same intensity grid.
%   mask1, mask2    Same-size logical or numeric arrays, [] for all true,
%                   or structs with Data, VoxelSpacing, and Origin.
%   spacing        Query-center stride in voxels, in [row column depth] order.
%   window         Interrogation-box half-width in voxels.
%   method         'none', 'centroid', or 'gaussian' (default).
%   imageGrid      Intensity-grid VoxelSpacing and Origin; required for mask structs.
% Outputs:
%   result         Struct with centerCoordinatesXYZ and allShifts for every
%                  query center, validCenterCoordinatesXYZ and shiftsXYZ for
%                  selected centers, queryGridSize, and the method used.
%
% See also setup3DPIV

% AI-WRITTEN: Created by OpenAI Codex on 2026-10-06.

if nargin < 2
    error('piv3d:estimateSparse:MissingImages', ...
        'IMAGE1 and IMAGE2 are required.');
end
if nargin < 5
    error('piv3d:estimateSparse:MissingSpacing', ...
        'SPACING is required as a positive integer [row col depth] vector.');
end
if nargin < 6
    error('piv3d:estimateSparse:MissingWindow', ...
        'WINDOW is required as a nonnegative integer half-width.');
end
if nargin < 7 || isempty(method)
    method = 'gaussian';
end

validateattributes(image1, {'numeric'}, {'real','nonempty'}, mfilename, 'image1');
validateattributes(image2, {'numeric'}, {'real','nonempty'}, mfilename, 'image2');
if ndims(image1) ~= 3 || ndims(image2) ~= 3
    error('piv3d:estimateSparse:ImagesMustBe3D', ...
        'IMAGE1 and IMAGE2 must be 3-D arrays.');
end
if ~isequal(size(image1), size(image2))
    error('piv3d:estimateSparse:ImageSizeMismatch', ...
        'IMAGE1 and IMAGE2 must have identical sizes.');
end
% FFT-based correlation expects floating-point input. Cast once at the API
% boundary so microscopy integer types are accepted consistently.
image1 = double(image1);
image2 = double(image2);
% Validate grid metadata before checking masks that depend on it.
if nargin < 8
    imageGrid = [];
end
if ~isempty(imageGrid)
    imageGrid = validateGrid(imageGrid, 'imageGrid');
end
mask1 = validateMask(mask1, size(image1), 'mask1', imageGrid);
mask2 = validateMask(mask2, size(image1), 'mask2', imageGrid);
validateattributes(spacing, {'numeric'}, ...
    {'real','finite','integer','positive','numel',3}, mfilename, 'spacing');
validateattributes(window, {'numeric'}, ...
    {'real','finite','integer','scalar','nonnegative'}, mfilename, 'window');

if isstring(method) && isscalar(method)
    method = char(method);
end
if ~ischar(method) || ~any(strcmpi(method, {'none','centroid','gaussian'}))
    error('piv3d:estimateSparse:InvalidMethod', ...
        'METHOD must be ''none'', ''centroid'', or ''gaussian''.');
end
method = lower(method);

% Correlate image windows and assemble the full and selected result rows.
[allShifts, centerCoordinatesXYZ, shiftsXYZ, ...
    validCenterCoordinatesXYZ, queryGridSize] = ...
    piv3d.internal.calc3DPIV_Sparse(image1, image2, mask1, mask2, ...
    double(spacing), double(window), method, imageGrid);

result = struct( ...
    'allShifts', allShifts, ...
    'centerCoordinatesXYZ', centerCoordinatesXYZ, ...
    'shiftsXYZ', shiftsXYZ, ...
    'validCenterCoordinatesXYZ', validCenterCoordinatesXYZ, ...
    'queryGridSize', queryGridSize, ...
    'method', method);
end

function mask = validateMask(mask, expectedSize, argumentName, imageGrid)
% Internal. Check either a same-grid array or an independently sampled mask.
if isempty(mask)
    mask = [];
    return
end
if isstruct(mask)
    mask = validateGrid(mask, argumentName);
    if isempty(imageGrid)
        error('piv3d:estimateSparse:MissingImageGrid', ...
            'IMAGEGRID is required when %s has grid metadata.', argumentName);
    end
    if ~isfield(mask, 'Data') || ~isMaskArray(mask.Data) || ...
            isempty(mask.Data) || ndims(mask.Data) > 3
        error('piv3d:estimateSparse:InvalidMask', ...
            '%s.Data must be a nonempty logical or real numeric mask array.', argumentName);
    end
elseif ~isMaskArray(mask) || ~isequal(size(mask), expectedSize)
    error('piv3d:estimateSparse:InvalidMask', ...
        '%s must be a logical or numeric array with the image size.', argumentName);
end
end

function valid = isMaskArray(data)
% Internal. Nonzero values in real numeric masks are interpreted as true.
valid = islogical(data) || (isnumeric(data) && isreal(data));
end

function grid = validateGrid(grid, argumentName)
% Internal. Normalize column or row metadata vectors for axis-wise arithmetic.
if ~isstruct(grid) || ~isscalar(grid) || ...
        ~all(isfield(grid, {'VoxelSpacing', 'Origin'}))
    error('piv3d:estimateSparse:InvalidGrid', ...
        '%s must be a scalar struct with VoxelSpacing and Origin.', argumentName);
end
validateattributes(grid.VoxelSpacing, {'numeric'}, ...
    {'real','finite','positive','vector','numel',3}, mfilename, ...
    [argumentName '.VoxelSpacing']);
validateattributes(grid.Origin, {'numeric'}, ...
    {'real','finite','vector','numel',3}, mfilename, [argumentName '.Origin']);
grid.VoxelSpacing = reshape(full(double(grid.VoxelSpacing)), 1, 3);
grid.Origin = reshape(full(double(grid.Origin)), 1, 3);
end

% -------------------------------------------------------------------------
% BEHAVIOR
% -------------------------------------------------------------------------
% Query a center if either mask selects it. An empty mask selects every
% center. At image edges, clip both interrogation boxes to the image bounds.
% The 'none' method returns the integer correlation-peak displacement.
% 'centroid' and 'gaussian' refine the peak separately along each array axis.
%
% For mask structs, sample the nearest mask voxel at each intensity-grid
% query center. Ties go to the higher index. The lower half-voxel edge is
% included and the upper half-voxel edge is excluded. Samples outside the
% mask extent are false. Correlation windows stay on the intensity grid.
%
% EXAMPLES
% -------------------------------------------------------------------------
% result = piv3d.estimateSparse(image1, image2, mask1, mask2, ...
%     [12 12 12], 24, 'none');
%
% imageGrid = struct('VoxelSpacing', [0.4 0.4 1], 'Origin', [0 0 0]);
% maskGrid = struct('Data', coarseMask, 'VoxelSpacing', [0.8 0.8 2], ...
%     'Origin', [4 8 0]);
% result = piv3d.estimateSparse(image1, image2, maskGrid, mask2, ...
%     [12 12 12], 24, 'gaussian', imageGrid);
%
% MATCHING RESULTS
% -------------------------------------------------------------------------
% Match coordinates and displacements by row within each output pair.
% Full-grid rows follow MATLAB linear indexing of queryGridSize. Skipped
% centers have zero displacement in allShifts. Use the selected pair to
% distinguish evaluated centers with zero displacement from skipped centers.
%
% UNITS AND COORDINATES
% -------------------------------------------------------------------------
% Both metadata vectors use [row column depth] order on aligned axes.
% Use a common physical unit. Origin locates the center of voxel (1,1,1).
% Output coordinates are one-based XYZ indices on the intensity grid.
% Displacements use XYZ voxel components from image1 to image2, with
% positive Y along increasing rows. For physical velocity, reorder voxel
% spacing to XYZ, scale the components, and divide by the frame interval.
