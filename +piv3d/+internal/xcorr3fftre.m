function [shiftrows,shiftcols,shiftdeps,shiftcorr, I, J, K]  = xcorr3fftre(image1,image2)
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
%XCORR3FFTRE Internal. Find the integer displacement peak by FFT correlation.
% Equal-size windows produce a periodic correlation map in voxel units.
    
    % Correlate the windows using the unnormalized cross-spectrum.
    F     = fftn(image1);
    Fc    = conj(fftn(image2));
    R     = F.*Fc;
    c     = ifftn(R);
    shiftcorr = ifftshift(c);

    % Locate the first maximum in MATLAB linear order on the shifted map.
    [~,maxInd] = max(shiftcorr(:));
    [I,J,K] = ind2sub(size(shiftcorr),maxInd);

    % Map shifted peak indices to signed lags for each array axis.
    [dim1ref,dim2ref,dim3ref] = piv3d.internal.makeShiftRefVecs(size(image1));
    
    shiftrows = dim1ref(I);
    shiftcols = dim2ref(J);
    shiftdeps = dim3ref(K);

end

