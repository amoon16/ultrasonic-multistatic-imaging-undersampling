%EXAMPLE_POINT_TARGET_SIMULATION Run the 32-Tx / 61-Rx point-target example.
%
% Run this script from the repository root or add the src folders to path.

clear;
clc;
close all;

projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'src')));

options = struct();
options.Nx = 256;
options.Ny = 256;
options.DX = 0.78;
options.DY = 0.78;
options.c = 340;
options.h = 0.3;
options.Nf = 16;
options.f1 = 38000;
options.f2 = 43000;
options.targetRadius = 0.01;
options.makePlots = true;

result = simulate_point_target(options);

fprintf('\nConfiguration used:\n');
fprintf('  Active transmitters: %d\n', size(result.activeTx,1));
fprintf('  Receivers:           %d\n', size(result.Rx,1));
fprintf('  Frequency points:    %d\n', numel(result.frequencies));
fprintf('  Frequency range:     %.1f–%.1f kHz\n', ...
    min(result.frequencies)/1e3, max(result.frequencies)/1e3);
