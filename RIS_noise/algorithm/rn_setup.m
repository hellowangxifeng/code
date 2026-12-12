function folders = rn_setup()
%RN_SETUP Register RIS_noise and read-only RIS_dynamic / RIS_phase paths.
here = fileparts(mfilename('fullpath'));       % ...\code\RIS_noise\algorithm
noiseRoot = fileparts(here);                   % ...\code\RIS_noise
root = fileparts(noiseRoot);                   % ...\code
dynAlg = fullfile(root,'RIS_dynamic','algorithm');
dynPlots = fullfile(root,'RIS_dynamic','plots');
assert(isfolder(dynAlg),'rn:Setup','Missing RIS_dynamic/algorithm at %s.',dynAlg);

addpath(dynAlg,dynPlots);
dynFolders = rd_setup();
addpath(here,fullfile(noiseRoot,'plots'));     % keep RIS_noise first on path

folders = dynFolders;
folders.noise = noiseRoot;
folders.noiseAlgorithm = here;
folders.noisePlots = fullfile(noiseRoot,'plots');
end
