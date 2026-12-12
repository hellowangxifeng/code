function c = rn_config(profile)
%RN_CONFIG Configuration for RIS_noise 7-curve comparison & standalone noise exclusion proof.
%   c = rn_config('smoke')       couples with RIS_dynamic/results/smoke/cache (fast)
%   c = rn_config('production')  couples with RIS_dynamic/results/cache (all U, z)
%
%   STRICT NO-REUSE POLICY:
%     - External Baseline 1 (Ishida et al., IEEE PJ 2025) and Baseline 2 (Salam et al.,
%       IEEE OJCOMS 2023) are implemented from scratch strictly following their papers
%       (no causal SO(3) pose prediction, no 1 cm glass dual-interface Fermat inverse,
%       no Weibull/Flat-top OT synthesis, no 1D Brent ABER/OP solver, no 99.9% active
%       tile truncation). They are evaluated on the exact same physical arrival sea
%       instant gTrue, physical LC hardware limits, and pure-AWGN EGG x GG link.
%     - The 5 RIS_dynamic curves (No-RIS Direct [Nennouche 2026], Steering-only,
%       Flat top, Robust ABER/OP, Max mean power) are loaded verbatim from
%       RIS_dynamic/results/<profile>/ris_dynamic.mat.
%     - Solar specular glint and non-Gaussian noise are strictly EXCLUDED from main optics.
if nargin==0, profile = 'smoke'; end
profile = validatestring(profile,{'smoke','production'});
folders = rn_setup();

c = rd_config(profile);
c.rnVersion = 'ris-noise-v3-true-baselines';
c.rnPaths = folders;
c.dynamicCacheFolder = c.cache.folder;               % read-only RIS_dynamic cache
c.dynamicMatFile = fullfile(c.output,'ris_dynamic.mat');

c.output = fullfile(folders.noise,'results',profile);
c.rnCacheFolder = fullfile(c.output,'cache');        % RIS_noise external baseline cache
c.figureFolder = fullfile(c.output,'figures');
c.rnUseCache = true;

%% 7-curve unified scheme catalog (4 RIS_dynamic + 3 external published baselines)
%  Order:
%    1. Robust ABER/OP (Proposed)     [RIS_dynamic verbatim]
%    2. Flat top                      [RIS_dynamic verbatim]
%    3. Steering-only                 [RIS_dynamic verbatim]
%    4. Max mean power                [RIS_dynamic verbatim]
%    5. Baseline 1: Ishida et al. 2025 (Discrete 1 deg steering + 0.5 deg divergence, Hold)
%    6. Baseline 2: Salam et al. 2023  (Per-element geometric OIRS aiming, Incoherent, Hold)
%    7. No-RIS Direct: Nennouche et al. 2026 [RIS_dynamic verbatim rough-sea direct link]
c.schemes.keys = { ...
    'robust_aber_op', ...
    'flat_top', ...
    'steering_only', ...
    'max_mean_power', ...
    'baseline1_ishida2025', ...
    'baseline2_salam2023', ...
    'baseline0_direct2026'};

c.schemes.labels = { ...
    'Proposed: Robust ABER/OP (Causal Weibull RIS)', ...
    'Ours: Flat top (Causal OT RIS)', ...
    'Ours: Steering-only (Causal Uniform RIS)', ...
    'Ours: Max mean power (Causal Focus RIS)', ...
    'Baseline 1: Ishida et al., IEEE PJ 2025 (Discrete Steer+Div)', ...
    'Baseline 2: Salam et al., OJCOMS 2023 (Geom. OIRS Aiming)', ...
    'No-RIS Direct: Nennouche et al., IEEE PJ 2026'};

c.schemes.short = { ...
    'Proposed (Robust)', ...
    'Flat top', ...
    'Steering-only', ...
    'Max mean power', ...
    'B1: Ishida 2025', ...
    'B2: Salam 2023', ...
    'No-RIS Direct'};

c.schemes.group = { ...
    'ours','ours','ours','ours','baseline','baseline','baseline'};

%% External Baseline 1 (Ishida et al., IEEE PJ 2025) paper parameters (Sec. III-A/C)
c.ishida2025.steeringStepDeg = 1.0;        % +/- 1 deg discrete steering step
c.ishida2025.divergenceStepDeg = 0.5;      % +/- 0.5 deg discrete half-divergence step
c.ishida2025.divergenceMinDeg = 0.5;
c.ishida2025.divergenceMaxDeg = 5.0;
c.ishida2025.outagePenalty = -50.0;        % reward penalty on disconnect (Sec. III-A)
c.ishida2025.motionGuardSigma = 2.0;       % cover ~2-sigma observed wave motion

%% Standalone analytical noise-exclusion screening (NOT injected into optical simulation)
c.noiseScreen.qElectronC = 1.602176634e-19;
c.noiseScreen.filterTransmittance = 0.70;
c.noiseScreen.filterBandwidthsNm = [1.0, 10.0, 30.0];
c.noiseScreen.elecBandwidthsHz = [1e7, 1e8, 1e9];
c.noiseScreen.diffuseRadiances = [0.015, 0.050];
c.noiseScreen.solarIrradiance532 = 1.85;
c.noiseScreen.seaFresnelR = 0.04;
c.noiseScreen.glassUncoatedR = 0.04;
c.noiseScreen.glassARCoatedR = 0.003;
c.noiseScreen.seaFacetFill = 0.10;
c.noiseScreen.negligiblePenaltyDB = 0.10;

c.eval.turbulenceRows = 1;
if strcmp(profile,'production')
    c.eval.turbulenceRows = 1:size(c.metrics.turbulence,1);
end
end
