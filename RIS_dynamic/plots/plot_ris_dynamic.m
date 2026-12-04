function files = plot_ris_dynamic(matFile,options)
%PLOT_RIS_DYNAMIC Draw every figure from a saved results file (no computation).
%   Fig1  irradiance at the RX             Fig6  complex field vs Monte Carlo
%   Fig2  ABER / OP, main condition        Fig7  required P_t vs height
%   Fig3  ocean EGG x atmospheric GG       Fig8  RX service region (99.9% tiles)
%   Fig4  ABER, height x wind grid         Fig9  latency & pose prediction impact
%   Fig5  OP, height x wind grid           Fig10 Route A vs Route B & direct w*(P_t)
here = fileparts(mfilename('fullpath'));
if nargin<1 || isempty(matFile)
    matFile = fullfile(fileparts(here),'results','ris_dynamic.mat');
end
if nargin<2, options = struct(); end
assert(isfile(matFile),'rd:Plot','Results file not found: %s (run rd_run first).',matFile);
loaded = load(matFile,'R');
R = loaded.R;
o = rd_plot_options(R,options,matFile);
if ~isfolder(o.outputFolder), mkdir(o.outputFolder); end
files = [rd_fig_irradiance(R,o);rd_fig_main(R,o);rd_fig_turbulence(R,o); ...
    rd_fig_grid(R,o,'aber');rd_fig_grid(R,o,'op');rd_fig_validation(R,o); ...
    rd_fig_required(R,o)];
if isfield(R,'serviceRegion')
    files = [files;rd_fig_service(R,o)];
end
if isfield(R,'comparison')
    if exist('rd_fig_delay','file')==2, files = [files;rd_fig_delay(R,o)]; end
    if exist('rd_fig_routes','file')==2, files = [files;rd_fig_routes(R,o)]; end
end
fprintf('Figures written to %s:\n',o.outputFolder);
fprintf('  %s\n',files);
end
