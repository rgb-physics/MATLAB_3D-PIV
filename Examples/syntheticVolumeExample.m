%% Sparse 3D PIV on a synthetic microscopy-like volume
% AI-WRITTEN: Created by OpenAI Codex on 2026-10-06.
% This example needs only MATLAB. Replace image1/image2/mask1/mask2 with
% arrays loaded from a microscopy dataset to apply the API to user data.

apiRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(apiRoot);

rng(1);
image1 = rand(64, 64, 48);
image2 = circshift(image1, [2 -3 1]);
mask1 = true(size(image1));
mask2 = true(size(image2));

spacing = [16 16 12];
windowHalfWidth = 8;
result = piv3d.estimateSparse(image1, image2, mask1, mask2, ...
    spacing, windowHalfWidth, 'gaussian');

figure;
quiver3(result.centerCoordinatesXYZ(:,1), ...
    result.centerCoordinatesXYZ(:,2), ...
    result.centerCoordinatesXYZ(:,3), ...
    result.allShifts(:,1), result.allShifts(:,2), result.allShifts(:,3));
axis equal;
xlabel('x (columns)');
ylabel('y (rows)');
zlabel('z (depth)');
title('Sparse 3D PIV displacement field (voxels per image pair)');
