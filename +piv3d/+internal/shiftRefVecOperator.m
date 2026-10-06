function [currDimRef] = shiftRefVecOperator(matSize, currDim)
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
%SHIFTREFVECOPERATOR Conducts the operation needed to generate a vector of
%reference indices for accessing a cross-correlation matrix

% Define vector boundaries
dispMax = floor(matSize/2);

% Define boundaries, flip, then circshift one since (1,1,1) = 0
currDimRef = circshift(flip(-dispMax(currDim):dispMax(currDim)),1);   

% Trim vector
currDimRef = currDimRef((end-matSize(currDim) + 1):end);

end

