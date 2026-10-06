function [dim1ref,dim2ref,dim3ref] = makeShiftRefVecs(matSize)
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
%MAKESHIFTREFVECS Generates 3 vectors corresponding to shifts in a shifted
%correlation matrix. Used for calculating PIV

dim1ref = shiftRefVecOperator(matSize, 1);
dim2ref = shiftRefVecOperator(matSize, 2);
if numel(matSize) == 3
    dim3ref = shiftRefVecOperator(matSize, 3);
end

end

