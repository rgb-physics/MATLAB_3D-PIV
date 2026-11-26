function [outNum] = mod1b(queryNums,baseNum)
% AI-COPIED: Copy of the user's existing Active Foam helper; not AI-originated.
%MOD1B Internal. Wrap indices into the one-based range 1 through baseNum.
% This keeps a neighbor across the FFT array boundary in the valid range.

outNum = mod(queryNums - 1, baseNum) + 1;

end

