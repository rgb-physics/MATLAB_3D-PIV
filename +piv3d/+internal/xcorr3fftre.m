function [shiftrows,shiftcols,shiftdeps,shiftcorr, I, J, K]  = xcorr3fftre(image1,image2)
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
%XCORR3FFTRE Calculate cross-correlation of 3D matrices in fourier space,
%using a shifted representation before accessing indices of region of
%highest correlation. Useful for PIV
    
    F     = fftn(image1);
    Fc    = conj(fftn(image2));
    R     = F.*Fc; % Phase correlation, Compute fft of image1 and conjugate fft of image2, elementwise multiply and normalise. 
    c     = ifftn(R); % Inverse fft of Phase correlation gives cross correlation map. 
    shiftcorr = ifftshift(c);

    % Shift xcorr mat and get index of maximal correlation
    [~,maxInd] = max(shiftcorr(:));
    [I,J,K] = ind2sub(size(shiftcorr),maxInd);

    % Generate vectors of shifts based on window size
    [dim1ref,dim2ref,dim3ref] = piv3d.internal.makeShiftRefVecs(size(image1));
    
    % Get shifts from reference vectors
    shiftrows = dim1ref(I);
    shiftcols = dim2ref(J);
    shiftdeps = dim3ref(K);

end

