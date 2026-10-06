function [shiftrows,shiftcols,shiftdeps, corrMat, I, J, K] = xcorr3fftSP(img1,img2,method)
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
%XCORR3FFTSP This function calculates the correlation between two volumes
%with sub-pixel resolution using one of three methods. 
%   - Method One: No sub-pixel correction
%   - Method Two: Centroid-based correction
%   - Method Three: 3pt. Gaussian correction
% These methods were taken from Pereyra's Julia implementation of QuickPIV
% published in BMC Bioinformatics: https://github.com/Marc-3d/quickPIV

% Define method
if nargin == 2
    method = 'none';
end

% [I J K] are indices of the maximum in the cross-correlation matrix c
[shiftrows,shiftcols,shiftdeps,corrMat, I, J, K] = ...
    piv3d.internal.xcorr3fftre(img1,img2);
corrVec = [I J K];  subCorr = [0 0 0];
% Define vectors used for boundary control (can't look beyond window bound)
[dim1ref,dim2ref,dim3ref] = piv3d.internal.makeShiftRefVecs(size(img1));
dimSize = [numel(dim1ref) numel(dim2ref) numel(dim3ref)];

% Based on method case, calculate correction
for currDim = 1:3
    % Define current unit vector
    unitVec = circshift([1 0 0],currDim - 1);
    vecScale = 1;
    % Edge case of max displacement
    if (corrVec(currDim) == 1) || (corrVec(currDim) == 2)
        vecScale = 0;
    end
    % Ensure that accessed indices are not out of bounds
    subVec = corrVec - unitVec*vecScale;
    sumVec = corrVec + unitVec*vecScale;
    sumVec(currDim) = piv3d.internal.mod1b(sumVec(currDim),dimSize(currDim));
    subInd = sub2ind(size(img1), subVec(1), subVec(2), subVec(3));
    sumInd = sub2ind(size(img1), sumVec(1), sumVec(2), sumVec(3));
    corrInd = sub2ind(size(img1), corrVec(1), corrVec(2), corrVec(3));
    % Calculate sub-pixel correction using selected method
    switch method
        case 'none'
            subCorr(currDim) = 0;
        case 'centroid'
            subCorr(currDim) = ( corrMat(sumInd) - corrMat(subInd) )/...
                ( corrMat(sumInd) + corrMat(corrInd) + corrMat(subInd) );       %Does not seem to work particularly well...
        case 'gaussian'
            subCorr(currDim) = ( log(corrMat(sumInd)) - log(corrMat(subInd)) )/...
                ( 2*log(corrMat(sumInd)) - 4*log(corrMat(corrInd)) + 2*log(corrMat(subInd)) );
    end
end

% Add correction
shiftrows = shiftrows + subCorr(1);
shiftcols = shiftcols + subCorr(2);
shiftdeps = shiftdeps + subCorr(3);

end

