function result = estimateSparse(image1, image2, mask1, mask2, spacing, window, method)
% AI-WRITTEN: Created by OpenAI Codex on 2026-10-06.
%ESTIMATESPARSE Estimate a sparse 3-D displacement field between two volumes.
%   RESULT = PIV3D.ESTIMATESPARSE(IMAGE1, IMAGE2, MASK1, MASK2, SPACING,
%   WINDOW, METHOD) estimates displacement vectors at regularly spaced
%   query centers that fall inside MASK1 or MASK2.
%
%   IMAGE1 and IMAGE2 are real, numeric 3-D arrays of equal size. MASK1 and
%   MASK2 are logical or numeric arrays with the same size. Pass [] for
%   either mask to use an all-true mask. SPACING is a positive integer
%   [row col depth] vector. WINDOW is the nonnegative integer half-width
%   of each interrogation box; boxes are clipped at image edges. METHOD is
%   'none', 'centroid', or 'gaussian' (default).
%
%   Result fields:
%     allShifts                  N-by-3 displacements for all query centers
%                                (zero for centers outside both masks)
%     centerCoordinatesXYZ       N-by-3 query coordinates in [x y z] order
%     shiftsXYZ                  M-by-3 displacements at valid centers
%     validCenterCoordinatesXYZ  M-by-3 valid coordinates in [x y z] order
%     queryGridSize              Size of the row/column/depth query grid
%     method                     Sub-pixel method used
%
%   Image indices are [row col depth], while returned coordinates and
%   displacement components are [x y z] = [col row depth]. Displacements
%   are in voxels per image pair. Convert them to physical velocity using
%   voxel spacing and the time between frames.
%
%   This entry point is designed for microscopy volumes and does not load
%   files or make assumptions about a particular segmentation format.

if nargin < 2
    error('piv3d:estimateSparse:MissingImages', ...
        'IMAGE1 and IMAGE2 are required.');
end
if nargin < 3 || isempty(mask1)
    mask1 = true(size(image1));
end
if nargin < 4 || isempty(mask2)
    mask2 = true(size(image2));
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
validateMask(mask1, size(image1), 'mask1');
validateMask(mask2, size(image2), 'mask2');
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

[allShifts, centerCoordinatesXYZ, shiftsXYZ, ...
    validCenterCoordinatesXYZ, queryGridSize] = ...
    piv3d.internal.calc3DPIV_Sparse(image1, image2, logical(mask1), ...
    logical(mask2), spacing, window, method);

result = struct( ...
    'allShifts', allShifts, ...
    'centerCoordinatesXYZ', centerCoordinatesXYZ, ...
    'shiftsXYZ', shiftsXYZ, ...
    'validCenterCoordinatesXYZ', validCenterCoordinatesXYZ, ...
    'queryGridSize', queryGridSize, ...
    'method', method);
end

function validateMask(mask, expectedSize, argumentName)
if ~(islogical(mask) || (isnumeric(mask) && isreal(mask))) || ...
        ~isequal(size(mask), expectedSize)
    error('piv3d:estimateSparse:InvalidMask', ...
        '%s must be a logical or numeric array with the image size.', argumentName);
end
end
