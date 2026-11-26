function [currDimRef] = shiftRefVecOperator(matSize, currDim)
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
%SHIFTREFVECOPERATOR Internal. Map shifted FFT indices to voxel displacements.

% Use the half-size of each array axis to bound the periodic lags.
dispMax = floor(matSize/2);

% Arrange lags in ifftshift order and use the image1-to-image2 sign.
currDimRef = circshift(flip(-dispMax(currDim):dispMax(currDim)),1);   

% Keep one lag per sample, dropping the duplicate endpoint for even sizes.
currDimRef = currDimRef((end-matSize(currDim) + 1):end);

end

