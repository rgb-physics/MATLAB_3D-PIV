function [indices,rows,cols,depths] = centeredBoxIndices(matSize,cenCoord,edgeLength)
% AI-REFACTORED: Adapted from the user's original PIV Core implementation.
%CENTEREDBOXINDICES Returns the indices of a box with edge length twice
%that passed as EDGELENGTH, centered at the corresponding coordinates
%CENCOORD. The indices will be bound, remaining within the matrix
%dimensions

% bound to matrix dimensions
minCoords = max(1, cenCoord - edgeLength);
maxCoords = min(matSize, cenCoord + edgeLength);
% get valid coordinates
[rows, cols, depths] = ndgrid(minCoords(1):maxCoords(1), minCoords(2):maxCoords(2), minCoords(3):maxCoords(3));
% convert to indices
indices = sub2ind(matSize, rows, cols, depths);

end

