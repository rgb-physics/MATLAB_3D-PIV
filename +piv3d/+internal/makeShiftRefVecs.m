function [dim1ref,dim2ref,dim3ref] = makeShiftRefVecs(matSize)
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
%MAKESHIFTREFVECS Internal. Build one displacement lookup per array axis.
% Positions in each vector match the shifted correlation indices on that axis.

dim1ref = piv3d.internal.shiftRefVecOperator(matSize, 1);
dim2ref = piv3d.internal.shiftRefVecOperator(matSize, 2);
if numel(matSize) == 3
    dim3ref = piv3d.internal.shiftRefVecOperator(matSize, 3);
end

end

