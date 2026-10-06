function [allShifts, cenCoords, shifts, validCenCoords, queryDims] = calc3DPIV_Sparse(img1, img2, mask1, mask2, spacing, window, method)
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
%CALC3DPIV_SPARSE computes 3D PIV flow fields based on cross-correlation of
% img1 and img2 over a set window size and at centers a set spacing apart.
% Query centers are checked before-hand to ensure that they are centered on
% regions of interest. Regions of interest are determined through masks
% corresponding to t1 and t2 with binarized values differentiating object
% and background. 
% NOTE: data is returned as [VX, VY, VZ] and [X,Y,Z] s.t. it can be plotted
% as a quiver plot overlayed over an image displayed with imshow or
% imagesc. I.e. 
%
% cols -> x; rows -> y; deps -> z
%
% where rows, cols and deps refer to indices in the img matrices and x,y,z
% refer to coordinates for scatter plots. 
% Likewise, a shift in cols of the xcorr matrix corresponds to a
% shift in x and a shift in rows corresponds to a shift in -y, so 
%
% shiftcols -> VX; shiftrows -> VY; shiftdeps -> VZ
%

% Define matrix dimensions
matSize = size(img1);
% Predefine indices of subvolume centers to query
rowCoords = min(max( round( unique([matSize(1)/2:-spacing(1):1, matSize(1)/2:spacing(1):matSize(1)]) ), 1),matSize(1));
colCoords = min(max( round( unique([matSize(2)/2:-spacing(2):1, matSize(2)/2:spacing(2):matSize(2)]) ), 1),matSize(2));
depCoords = min(max( round( unique([matSize(3)/2:-spacing(3):1, matSize(3)/2:spacing(3):matSize(3)]) ), 1),matSize(3));
[rowCens, colCens, depCens] = ndgrid(rowCoords,colCoords,depCoords);    %use ndgrid since taking dims from a matrix, not vector of coords
cenInds = [rowCens(:) colCens(:) depCens(:)];
cenCoords = [colCens(:) rowCens(:) depCens(:)];     % cols -> x; rows -> y; deps -> z

% Cross-reference centers with masks to remove erroneous query points
fullMask = mask1 | mask2;
centerInds = sub2ind(matSize, rowCens(:), colCens(:), depCens(:));
indsInMask = fullMask(centerInds);
validCenInds = cenInds(indsInMask,:);
validCenCoords = cenCoords(indsInMask,:);

% Instantiate storage
allShifts = zeros(size(cenInds));
shiftsrows = zeros(size(validCenInds,1),1);
shiftscols = shiftsrows; shiftsdeps = shiftsrows;

% Iterate through each valid center and do PIV
parfor currVol = 1:size(validCenInds,1)
    boxInds = piv3d.internal.centeredBoxIndices(matSize, validCenInds(currVol,:), window);
    subImg1 = img1(boxInds); subImg2 = img2(boxInds);
    [shiftsrows(currVol),shiftscols(currVol),shiftsdeps(currVol)] = ...
        piv3d.internal.xcorr3fftSP(subImg1,subImg2,method);
end

% Add zero velocities at skipped query points
shifts = [shiftscols shiftsrows shiftsdeps]; %Note swap from rows -> y and cols -> x
allShifts(indsInMask,:) = shifts;
% Size of query point matrix
queryDims = size(rowCens);

end

