function [outNum] = mod1b(queryNums,baseNum)
% AI-COPIED: Copy of the user's existing Active Foam helper; not AI-originated.
%MOD1B Returns queryNum modulo baseNum in a range between 1 and baseNum
%rather than 0 and baseNum-1. Useful for 1-indexed systems

outNum = mod(queryNums - 1, baseNum) + 1;

end

