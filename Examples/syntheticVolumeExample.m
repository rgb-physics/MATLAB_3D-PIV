%% Sparse 3D PIV on moving synthetic Gaussian particles
% This example adapts the Gaussian-particle setup in
% generateDummyGaussiansDynamic.m to the public piv3d API. Each particle
% receives its own random 3D displacement, with magnitude no greater than
% one tenth of the cubic volume side length.

apiRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(apiRoot);

rng(1); % Make the synthetic example repeatable.

%% Particle and volume settings
volumeSide = 100;
volumeSize = [volumeSide volumeSide volumeSide]; % [rows columns depth]
numParticles = 7;
sigma = 3.5; % Gaussian standard deviation, in voxels.
maxDisplacement = volumeSide / 10;

% Keep each particle and its displaced position several sigma from the
% image edge so the rendered Gaussians remain inside both volumes.
edgeMargin = ceil(maxDisplacement + 3 * sigma);

%% Random particle centers and per-particle displacements
spacing = [5 5 5];
windowHalfWidth = 16;
method = 'gaussian';

% Select centers from the same regular grid used by the PIV estimator. This
% ensures the query grid samples the particle masks at the particle centers.
axisCenters = unique(round([volumeSide/2:-spacing(1):1, ...
    volumeSide/2:spacing(1):volumeSide]));
axisCenters = axisCenters(axisCenters >= edgeMargin & ...
    axisCenters <= volumeSide - edgeMargin);
[rowGrid, colGrid, depthGrid] = ndgrid(axisCenters, axisCenters, axisCenters);
candidateCentersXYZ = [colGrid(:), rowGrid(:), depthGrid(:)];

minParticleSeparation = 2 * windowHalfWidth;
particleCentersXYZ = zeros(numParticles, 3);
numAccepted = 0;
candidateOrder = randperm(size(candidateCentersXYZ, 1));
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
if numAccepted < numParticles
    error('syntheticVolumeExample:InsufficientParticleLocations', ...
        'Could not place all particles with the requested separation.');
end

% Draw independent random directions and speeds. The normalization makes
% each displacement magnitude lie in [0, maxDisplacement].
randomDirections = randn(numParticles, 3);
randomDirections = randomDirections ./ vecnorm(randomDirections, 2, 2);
particleSpeeds = maxDisplacement * rand(numParticles, 1);
particleDisplacementsXYZ = randomDirections .* particleSpeeds;
nextParticleCentersXYZ = particleCentersXYZ + particleDisplacementsXYZ;

%% Render the two particle volumes and estimate their displacement field
image1 = renderGaussianParticles(volumeSize, particleCentersXYZ, sigma);
image2 = renderGaussianParticles(volumeSize, nextParticleCentersXYZ, sigma);
mask1 = image1 > 0.1;
mask2 = image2 > 0.1;

result = piv3d.estimateSparse(image1, image2, mask1, mask2, ...
    spacing, windowHalfWidth, method);

%% Compare known particle displacements with estimated PIV vectors
figure;
quiver3(particleCentersXYZ(:,1), particleCentersXYZ(:,2), ...
    particleCentersXYZ(:,3), particleDisplacementsXYZ(:,1), ...
    particleDisplacementsXYZ(:,2), particleDisplacementsXYZ(:,3), ...
    0, 'r', 'LineWidth', 1.5);
hold on;
quiver3(result.validCenterCoordinatesXYZ(:,1), ...
    result.validCenterCoordinatesXYZ(:,2), ...
    result.validCenterCoordinatesXYZ(:,3), ...
    result.shiftsXYZ(:,1), result.shiftsXYZ(:,2), result.shiftsXYZ(:,3), ...
    0, 'b');
scatter3(particleCentersXYZ(:,1), particleCentersXYZ(:,2), ...
    particleCentersXYZ(:,3), 36, 'g', 'filled');
axis equal;
xlim([1 volumeSide]); ylim([1 volumeSide]); zlim([1 volumeSide]);
xlabel('x (columns)');
ylabel('y (rows)');
zlabel('z (depth)');
title(sprintf('Random Gaussian particle displacements (maximum %.1f voxels)', ...
    maxDisplacement));
legend('Known particle displacements', 'Estimated PIV displacements', ...
    'Initial particle centers', 'Location', 'best');
grid on;

%% Local helper: sum isotropic 3D Gaussian particles into a volume
function image = renderGaussianParticles(volumeSize, centersXYZ, sigma)
[rowGrid, colGrid, depthGrid] = ndgrid(1:volumeSize(1), ...
    1:volumeSize(2), 1:volumeSize(3));
image = zeros(volumeSize);
for particleIndex = 1:size(centersXYZ, 1)
    centerX = centersXYZ(particleIndex, 1);
    centerY = centersXYZ(particleIndex, 2);
    centerZ = centersXYZ(particleIndex, 3);
    radiusSquared = (colGrid - centerX).^2 + (rowGrid - centerY).^2 + ...
        (depthGrid - centerZ).^2;
    image = image + exp(-radiusSquared / (2 * sigma^2));
end
end
