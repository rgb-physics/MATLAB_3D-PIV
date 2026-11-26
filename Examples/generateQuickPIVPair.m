function [image1, image2, centersRCD] = generateQuickPIVPair(volumeSize, shiftRCD, options)
%GENERATEQUICKPIVPAIR Render the QuickPIV 3D synthetic particle model.
%   All spatial inputs are [row column depth], in voxels. Diameter is the
%   upstream dt parameter and equals four Gaussian standard deviations.
%   Count is the total particle count unless BlockSize is supplied, when
%   it is the count per complete, non-overlapping block.
%
%   Model adapted from Pereyra et al. (2021), QuickPIV Evaluation branch:
%   https://github.com/Marc-3d/quickPIV/blob/Evaluation/src/syntheticParticles.jl
%   This generator uses MATLAB's seeded random stream and an exact common
%   translation. It generates raw intensities with no added noise.

arguments
    volumeSize (1,3) double {mustBeInteger, mustBeGreaterThanOrEqual(volumeSize, 2)}
    shiftRCD (1,3) double {mustBeReal, mustBeFinite}
    options.Count (1,1) double {mustBeInteger, mustBePositive} = 100000
    options.BlockSize double {mustBeInteger, mustBePositive} = []
    options.Diameter (1,1) double {mustBeReal, mustBeFinite, mustBePositive} = 2
    options.Seed (1,1) double {mustBeInteger, mustBeNonnegative} = 1
end

stream = RandStream('mt19937ar', 'Seed', options.Seed);
if isempty(options.BlockSize)
    centersRCD = rand(stream, options.Count, 3) .* volumeSize;
else
    validateattributes(options.BlockSize, {'double'}, ...
        {'size', [1 3]}, mfilename, 'BlockSize');
    blockSize = options.BlockSize;
    [rows, cols, depths] = ndgrid(0:blockSize(1):volumeSize(1)-blockSize(1), ...
        0:blockSize(2):volumeSize(2)-blockSize(2), ...
        0:blockSize(3):volumeSize(3)-blockSize(3));
    origins = [rows(:), cols(:), depths(:)];
    origins = repelem(origins, options.Count, 1);
    centersRCD = origins + rand(stream, size(origins)) .* blockSize;
end
centersRCD = sortrows(centersRCD, 3);
image1 = renderVolume(centersRCD, volumeSize, options.Diameter);
image2 = renderVolume(centersRCD + shiftRCD, volumeSize, options.Diameter);
end

function image = renderVolume(centers, volumeSize, diameter)
peak = 255;
% The notebook sets the truncation threshold to 0.001 times the peak.
radius = round(diameter * sqrt(log(1000) / 8));
scale = -8 / diameter^2;
image = zeros(volumeSize);
for particle = 1:size(centers, 1)
    center = centers(particle, :);
    low = max(1, floor(center - radius));
    high = min(volumeSize, floor(center + radius));
    rows = low(1):high(1);
    cols = low(2):high(2);
    depths = reshape(low(3):high(3), 1, 1, []);
    intensity = peak * exp(scale * ((rows(:) - center(1)).^2 + ...
        (cols - center(2)).^2 + (depths - center(3)).^2));
    image(rows, cols, depths) = image(rows, cols, depths) + intensity;
end
end
