function rootFolder = setup3DPIV()
%SETUP3DPIV Add the 3D PIV API root to the MATLAB path.
% Inputs:
%   None. Run from the repository root or with the function on the path.
% Outputs:
%   rootFolder  Absolute path to the folder containing the +piv3d package.
%
% See also piv3d.estimateSparse

% AI-WRITTEN: Created by OpenAI Codex on 2026-10-06.

% Resolve the package root relative to this file.
rootFolder = fileparts(mfilename('fullpath'));
addpath(rootFolder);
end
