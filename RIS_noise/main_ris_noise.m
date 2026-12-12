%% RIS_noise one-click entry: published-paper baseline comparison & noise necessity study.
%  Directly couples with RIS_dynamic cached dynamic sea-surface & complex-field results
%  (no expensive MC/wave recomputation). Compute and plotting are strictly decoupled:
%    - algorithm/rn_run.m   -> writes results/<profile>/ris_noise.mat + CSV tables
%    - plots/plot_ris_noise -> reads that MAT file only and exports PNG/FIG figures
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'algorithm'),fullfile(here,'plots'));
rn_setup();

%% ---------------- choices ----------------
profile   = 'smoke';    % 'smoke' (fast, couples with RIS_dynamic/results/smoke/cache)
                        % 'production' (full U=[3 9 12], z=[10 20 30 50] cached sea)
doCompute = true;       % false: only redraw figures from saved MAT
doPlot    = true;

%% ---------------- run ----------------
c = rn_config(profile);
if doCompute
    R = rn_run(c);
end
if doPlot
    plot_ris_noise(fullfile(c.output,'ris_noise.mat'));
end
