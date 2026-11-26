%% Sparse 3D PIV on moving synthetic Gaussian particles
% Run this script to compare estimated and prescribed displacements in
% voxels. The first comparison uses randomly placed particles. The second
% places particles on the query grid so their centers are sampled directly.
% Each rendered volume and its coordinate grids scale with matSide^3.

apiRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(apiRoot);

% rng(1); % Make the synthetic example repeatable.

%% Particle and volume settings
matSide = 200;
matSize = [matSide matSide matSide]; % [rows columns depth]
numParticles = 15;
sigma = 3.5; % Gaussian standard deviation, in voxels.
maxDispPercent = 10;
% maxDisplacement = matSize / maxDispPercent;
maxDisplacement = [10 10 10];
% Set the query stride and window half-width in voxel units.
spacing = [8 8 8];
windowHalfWidth = 16;
method = 'gaussian';

%% Random particle centers and per-particle displacements

% Keep each particle and its displaced position several sigma from the
% image edge so the rendered Gaussians remain inside both volumes.
edgeMargin = ceil(maxDisplacement + 3 * sigma);

% Draw particle centers in XYZ within the allowable interior.
cenBnds = [edgeMargin; (matSize - edgeMargin)];
limitMagnitude = diff(cenBnds);
centersT1 = rand(numParticles,3).*limitMagnitude + edgeMargin;

% Draw unit directions and independent uniform displacement scales.
randomDirections = randn(numParticles, 3);
randomDirections = randomDirections ./ vecnorm(randomDirections, 2, 2);
% Scale the direction components by the corresponding XYZ displacement limits.
particleSpeeds = (maxDisplacement) .* rand(numParticles, 1);
particleDisplacementsXYZ = randomDirections .* particleSpeeds;
centersT2 = centersT1 + particleDisplacementsXYZ;

% Render both frames and threshold their intensities for center selection.
img1 = renderGaussianParticles(matSize, centersT1, sigma);
img2 = renderGaussianParticles(matSize, centersT2, sigma);
mask1 = img1 > 0.1;
mask2 = img2 > 0.1;

% Calculate 3D PIV
result = piv3d.estimateSparse(img1, img2, mask1, mask2, ...
    spacing, windowHalfWidth, method);

%% Compare known particle displacements with estimated PIV vectors
figure;
quiver3(result.validCenterCoordinatesXYZ(:,1), ...
    result.validCenterCoordinatesXYZ(:,2), ...
    result.validCenterCoordinatesXYZ(:,3), ...
    result.shiftsXYZ(:,1), result.shiftsXYZ(:,2), result.shiftsXYZ(:,3), ...
    0, 'b');
hold on;
quiver3(centersT1(:,1), centersT1(:,2), ...
    centersT1(:,3), particleDisplacementsXYZ(:,1), ...
    particleDisplacementsXYZ(:,2), particleDisplacementsXYZ(:,3), ...
    0, 'r', 'LineWidth', 1.5);
scatter3(centersT1(:,1), centersT1(:,2), ...
    centersT1(:,3), 36, 'g', 'filled');
scatter3(centersT2(:,1), centersT2(:,2), ...
    centersT2(:,3), 36, [.4 .6 .9], 'filled');
axis equal;
xlim([1  matSize(1)]); ylim([1  matSize(2)]); zlim([1 matSize(3)]);
xlabel('x (columns)');
ylabel('y (rows)');
zlabel('z (depth)');
title('Random Gaussian particle displacements');
legend('Known particle displacements', 'Estimated PIV displacements', ...
    'Initial particle centers', 'Shifted particle centers', 'Location', 'best');
grid on;

%% Compare known displacements with PIV vectors calculated AT particle centers
% Select centers from the same regular grid used by the PIV estimator. This
% ensures the query grid samples the particle masks at the particle centers.
edgeMargin = ceil(min(maxDisplacement) + 3 * sigma);

axisCenters = unique(round([matSide/2:-spacing(1):1, ...
    matSide/2:spacing(1):matSide]));
axisCenters = axisCenters(axisCenters >= edgeMargin & ...
    axisCenters <= matSide - edgeMargin);
[cenRows, cenCols, cenDeps] = ndgrid(axisCenters, axisCenters, axisCenters);
% Reorder query-center columns from [row column depth] to XYZ.
candidateCentersXYZ = [cenCols(:), cenRows(:), cenDeps(:)];

minParticleSeparation = 2 * windowHalfWidth;
particleCentersXYZ = zeros(numParticles, 3);
numAccepted = 0;
candidateOrder = randperm(size(candidateCentersXYZ, 1));
% Visit candidate centers in random order and retain separated particles.
for candidateIndex = candidateOrder
    candidate = candidateCentersXYZ(candidateIndex, :);
    if numAccepted == 0 || all(vecnorm(particleCentersXYZ(1:numAccepted, :) - ...
            candidate, 2, 2) >= minParticleSeparation)
        numAccepted = numAccepted + 1;
        particleCentersXYZ(numAccepted, :) = candidate;
        if numAccepted == numParticles
            break;
        end
    end
end

% Draw unit directions and independent uniform displacement scales.
randomDirections = randn(numParticles, 3);
randomDirections = randomDirections ./ vecnorm(randomDirections, 2, 2);
% Use the smallest component limit as the scalar displacement bound.
particleSpeeds = min(maxDisplacement) * rand(numParticles, 1);
particleDisplacementsXYZ = randomDirections .* particleSpeeds;
nextParticleCentersXYZ = particleCentersXYZ + particleDisplacementsXYZ;

% Render the two particle volumes and estimate their displacement field
image1 = renderGaussianParticles(matSize, particleCentersXYZ, sigma);
image2 = renderGaussianParticles(matSize, nextParticleCentersXYZ, sigma);
mask1 = image1 > 0.1;
mask2 = image2 > 0.1;
result = piv3d.estimateSparse(image1, image2, mask1, mask2, ...
    spacing, windowHalfWidth, method);

%% Compare known particle displacements with estimated PIV vectors
figure;
quiver3(result.validCenterCoordinatesXYZ(:,1), ...
    result.validCenterCoordinatesXYZ(:,2), ...
    result.validCenterCoordinatesXYZ(:,3), ...
    result.shiftsXYZ(:,1), result.shiftsXYZ(:,2), result.shiftsXYZ(:,3), ...
    0, 'b');
hold on;
quiver3(particleCentersXYZ(:,1), particleCentersXYZ(:,2), ...
    particleCentersXYZ(:,3), particleDisplacementsXYZ(:,1), ...
    particleDisplacementsXYZ(:,2), particleDisplacementsXYZ(:,3), ...
    0, 'r', 'LineWidth', 1.5);
scatter3(particleCentersXYZ(:,1), particleCentersXYZ(:,2), ...
    particleCentersXYZ(:,3), 36, 'g', 'filled');
scatter3(nextParticleCentersXYZ(:,1), nextParticleCentersXYZ(:,2), ...
    nextParticleCentersXYZ(:,3), 36, 'p', 'filled');
axis equal;
xlim([1  matSize(1)]); ylim([1  matSize(2)]); zlim([1 matSize(3)]);
xlabel('x (columns)');
ylabel('y (rows)');
zlabel('z (depth)');
title('Random Gaussian particle displacements');
legend('Known particle displacements', 'Estimated PIV displacements', ...
    'Initial particle centers', 'Location', 'best');
grid on;

%% Local helper: sum isotropic 3D Gaussian particles into a volume
function image = renderGaussianParticles(volumeSize, centersXYZ, sigma)
% Internal. Render isotropic Gaussians using XYZ centers and sigma in voxels.
[rowGrid, colGrid, depthGrid] = ndgrid(1:volumeSize(1), ...
    1:volumeSize(2), 1:volumeSize(3));
image = zeros(volumeSize);
% Accumulate one Gaussian per particle, matching XYZ to column, row, and depth.
for particleIndex = 1:size(centersXYZ, 1)
    centerX = centersXYZ(particleIndex, 1);
    centerY = centersXYZ(particleIndex, 2);
    centerZ = centersXYZ(particleIndex, 3);
    radiusSquared = (colGrid - centerX).^2 + (rowGrid - centerY).^2 + ...
        (depthGrid - centerZ).^2;
    image = image + exp(-radiusSquared / (2 * sigma^2));
end
end
