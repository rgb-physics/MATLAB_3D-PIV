function rootFolder = setup3DPIV()
% AI-WRITTEN: Created by OpenAI Codex on 2026-10-06.
%SETUP3DPIV Add the 3D PIV API root to the MATLAB path.
%   Call this function after changing MATLAB's current folder to the
%   '3D PIV' directory, or call it by its full path. Archived scripts and
%   historical implementations are not added to the path.

rootFolder = fileparts(mfilename('fullpath'));
addpath(rootFolder);
end
