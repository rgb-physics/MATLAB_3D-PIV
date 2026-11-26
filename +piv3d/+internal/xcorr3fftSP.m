function [shiftrows,shiftcols,shiftdeps, corrMat, I, J, K] = xcorr3fftSP(img1,img2,method)
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
%XCORR3FFTSP Internal. Refine a 3-D correlation peak along each array axis.
% Return the integer peak for 'none', or estimate a fractional-voxel
% offset from three samples for 'centroid' or 'gaussian'.
% These methods were taken from Pereyra's Julia implementation of QuickPIV
% published in BMC Bioinformatics: https://github.com/Marc-3d/quickPIV

% Direct internal calls default to the integer peak.
if nargin == 2
    method = 'none';
end

% Locate the integer peak and retain its shifted correlation indices.
[shiftrows,shiftcols,shiftdeps,corrMat, I, J, K] = ...
    piv3d.internal.xcorr3fftre(img1,img2);
corrVec = [I J K];  subCorr = [0 0 0];
% Use the lookup lengths as the periods for wrapping neighbor indices.
[dim1ref,dim2ref,dim3ref] = piv3d.internal.makeShiftRefVecs(size(img1));
dimSize = [numel(dim1ref) numel(dim2ref) numel(dim3ref)];

% Refine the peak separately along rows, columns, and depth.
for currDim = 1:3
    unitVec = circshift([1 0 0],currDim - 1);
    vecScale = 1;
    % Collapse both neighbors onto the peak at the first two axis indices.
    if (corrVec(currDim) == 1) || (corrVec(currDim) == 2)
        vecScale = 0;
    end
    % Wrap the forward neighbor at the periodic correlation boundary.
    subVec = corrVec - unitVec*vecScale;
    sumVec = corrVec + unitVec*vecScale;
    sumVec(currDim) = piv3d.internal.mod1b(sumVec(currDim),dimSize(currDim));
    subInd = sub2ind(size(img1), subVec(1), subVec(2), subVec(3));
    sumInd = sub2ind(size(img1), sumVec(1), sumVec(2), sumVec(3));
    corrInd = sub2ind(size(img1), corrVec(1), corrVec(2), corrVec(3));
    % Use three correlation samples along the current axis.
    switch method
        case 'none'
            subCorr(currDim) = 0;
        case 'centroid'
            % Increasing the FFT index decreases the reported displacement.
            subCorr(currDim) = ( corrMat(subInd) - corrMat(sumInd) )/...
                ( corrMat(sumInd) + corrMat(corrInd) + corrMat(subInd) );
        case 'gaussian'
            % The real-valued log fit assumes positive correlation samples.
            subCorr(currDim) = ( log(corrMat(sumInd)) - log(corrMat(subInd)) )/...
                ( 2*log(corrMat(sumInd)) - 4*log(corrMat(corrInd)) + 2*log(corrMat(subInd)) );
    end
end

% Apply the fractional offsets in [row column depth] order.
shiftrows = shiftrows + subCorr(1);
shiftcols = shiftcols + subCorr(2);
shiftdeps = shiftdeps + subCorr(3);

end

