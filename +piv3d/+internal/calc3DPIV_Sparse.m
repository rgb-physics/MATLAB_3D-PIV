function [allShifts, cenCoords, shifts, validCenCoords, queryDims] = calc3DPIV_Sparse(img1, img2, mask1, mask2, spacing, window, method, imageGrid)
%CALC3DPIV_SPARSE Internal. Correlate paired windows at selected query centers.
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.

% Build query axes outward from the image midpoint in [row column depth]
% order, then round the centers to one-based voxel indices.
matSize = size(img1);
rowCoords = min(max( round( unique([matSize(1)/2:-spacing(1):1, matSize(1)/2:spacing(1):matSize(1)]) ), 1),matSize(1));
colCoords = min(max( round( unique([matSize(2)/2:-spacing(2):1, matSize(2)/2:spacing(2):matSize(2)]) ), 1),matSize(2));
depCoords = min(max( round( unique([matSize(3)/2:-spacing(3):1, matSize(3)/2:spacing(3):matSize(3)]) ), 1),matSize(3));
[rowCens, colCens, depCens] = ndgrid(rowCoords,colCoords,depCoords);
cenInds = [rowCens(:) colCens(:) depCens(:)];
% Reorder center columns from [row column depth] to XYZ for output.
cenCoords = [colCens(:) rowCens(:) depCens(:)];

% Select centers that are foreground in either mask.
indsInMask = sampleMask(mask1, cenInds, matSize, imageGrid) | ...
    sampleMask(mask2, cenInds, matSize, imageGrid);
validCenInds = cenInds(indsInMask,:);
validCenCoords = cenCoords(indsInMask,:);

% Reserve full-grid rows and separate displacement components for selected centers.
allShifts = zeros(size(cenInds));
shiftsrows = zeros(size(validCenInds,1),1);
shiftscols = shiftsrows; shiftsdeps = shiftsrows;

% For each selected center, correlate corresponding clipped windows.
parfor currVol = 1:size(validCenInds,1)
    boxInds = piv3d.internal.centeredBoxIndices(matSize, validCenInds(currVol,:), window);
    subImg1 = img1(boxInds); subImg2 = img2(boxInds);
    [shiftsrows(currVol),shiftscols(currVol),shiftsdeps(currVol)] = ...
        piv3d.internal.xcorr3fftSP(subImg1,subImg2,method);
end

% Reorder displacement columns from [row column depth] to XYZ for output.
shifts = [shiftscols shiftsrows shiftsdeps];
% Scatter selected displacements back into full-grid rows, leaving zero elsewhere.
allShifts(indsInMask,:) = shifts;
% Record the shape needed to reshape the full-grid rows by array axis.
queryDims = size(rowCens);

end


function selected = sampleMask(mask, centers, imageSize, imageGrid)
% Internal. Sample mask membership at one-based intensity-grid centers.
if isempty(mask)
    selected = true(size(centers, 1), 1);
elseif isstruct(mask)
    maskSize = [size(mask.Data, 1), size(mask.Data, 2), size(mask.Data, 3)];
    % Convert image indices to physical offsets from the first mask center,
    % then divide by mask voxel spacing along the aligned array axes.
    offset = imageGrid.Origin - mask.Origin;
    voxelOffsets = ((centers - 1) .* imageGrid.VoxelSpacing + offset) ...
        ./ mask.VoxelSpacing;
    % Sample the nearest mask voxel, rounding ties toward the higher index.
    indices = floor(voxelOffsets + 0.5) + 1;
    inside = all(indices >= 1 & indices <= maskSize, 2);
    indices = indices(inside, :);
    selected = false(size(centers, 1), 1);
    linear = sub2ind(maskSize, indices(:, 1), indices(:, 2), indices(:, 3));
    selected(inside) = logical(mask.Data(linear));
else
    linear = sub2ind(imageSize, centers(:, 1), centers(:, 2), centers(:, 3));
    selected = logical(mask(linear));
end
end
