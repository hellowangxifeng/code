function plot_ris_noise(matFile)
%PLOT_RIS_NOISE Decoupled plotting entry (reads ris_noise.mat only; no simulation).
if nargin==0
    here = fileparts(fileparts(mfilename('fullpath')));
    matFile = fullfile(here,'results','smoke','ris_noise.mat');
end
assert(isfile(matFile),'rn:PlotMissingMat','Cannot find %s. Run rn_run first.',matFile);
S = load(matFile,'R');
R = S.R;
figDir = fullfile(fileparts(matFile),'figures');
if ~isfolder(figDir), mkdir(figDir); end

rn_fig_baselines_main(R,figDir);
rn_fig_spots_and_gain(R,figDir);
rn_fig_noise_screening(R,figDir);
fprintf('[plot_ris_noise] Exported 3 figures to %s\n',figDir);
end
