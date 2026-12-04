%% RIS_dynamic one-click entry (v5): direct optimal synthesis, 99.9% spot-covered tiles,
%  causal pose-latency prediction, global RX service region & Route A/B benchmark.
%  Press F5. Compute and plotting are decoupled: rd_run writes results/ris_dynamic.mat
%  plus CSV tables; plot_ris_dynamic only reads that file.
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'algorithm'),fullfile(here,'plots'));
rd_setup();

%% ---------------- choices ----------------
profile   = 'production';   % 'smoke' = fast end-to-end check (results/smoke)
doCompute = true;           % false: only redraw figures from saved MAT
doPlot    = true;

%% ---------------- parameters (defaults in algorithm/rd_config.m) ----------------
c = rd_config(profile);
% c.array.spotCoverage   = 0.999;          % 99.9% incident-spot tile truncation
% c.delay.profile        = 'nominal';      % 'ideal' | 'min' (15.2 ms) | 'nominal' (42.0 ms) | 'max' (68.9 ms)
% c.delay.predictor      = 'auto';         % 'ideal' | 'hold' | 'cv' | 'ca' | 'ar' | 'harmonic' | 'auto'
% c.rx.coneAnchor        = 'edge';         % 'edge' (normal-ward) or 'center' (all-time wave centre)
% c.scene.distancesM     = [10 20 30 50];  % RX plane height above calm RIS centre (m)
% c.sea.windsMps         = [3 9 12];       % sea states (m/s)
% c.run.parallel         = true;           % parfor over RIS programs when Parallel Toolbox is installed

plotOptions = struct();                    % see plots/rd_plot_options.m

%% ---------------- run ----------------
if doCompute
    R = rd_run(c);
end
if doPlot
    plot_ris_dynamic(fullfile(c.output,'ris_dynamic.mat'),plotOptions);
end
