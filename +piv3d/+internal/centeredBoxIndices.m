function [indices,rows,cols,depths] = centeredBoxIndices(matSize,cenCoord,edgeLength)
%CENTEREDBOXINDICES Internal. Return voxel indices for a clipped interrogation box.
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
% cenCoord follows [row column depth] order. edgeLength is the inclusive
% half-width in voxels, so an unclipped axis has 2*edgeLength + 1 samples.

% Clip both limits to the image bounds before constructing the index grids.
minCoords = max(1, cenCoord - edgeLength);
maxCoords = min(matSize, cenCoord + edgeLength);
[rows, cols, depths] = ndgrid(minCoords(1):maxCoords(1), minCoords(2):maxCoords(2), minCoords(3):maxCoords(3));
% Preserve the box shape when indexing each input volume.
indices = sub2ind(matSize, rows, cols, depths);

end

