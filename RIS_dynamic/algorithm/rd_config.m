function c = rd_config(profile)
%RD_CONFIG All inputs of the dynamic-sea RIS versus no-RIS study (v5).
%   c = rd_config()          production settings (README / 算法与图件说明.md)
%   c = rd_config('smoke')   fast end-to-end check written to results/smoke
%
%   Key v5 capabilities:
%     1. 99.9% incident-spot tile truncation (c.array.spotCoverage = 0.999)
%     2. Direct link-budget optimal spot & phase synthesis (no 19-grid enumeration)
%     3. Causal pose prediction & effective jitter via RIS_delay (rdl_*)
%     4. Per-height RX service-region analysis across dynamic sea states
if nargin==0, profile = 'production'; end
profile = validatestring(profile,{'production','smoke'});
rd_setup();
c = rp_stage2_config();                 % RIS_phase stage-two optical constants (read-only)
paths = rd_setup();                     % keep RIS_dynamic first on the path
c.version = 'ris-dynamic-v5';
c.profile = profile;
c.paths = paths;
c.output = fullfile(paths.dynamic,'results');
c.cache.enabled = true;
c.cache.folder = fullfile(c.output,'cache');

%% Geometry & 99.9% incident-spot tile truncation
c.scene.incidenceDeg = 40;              % calm-sea water-side incidence of TX axis (deg)
c.scene.distancesM = [10 20 30 50];     % RX plane height above calm LC-screen centre (m)
c.main.distanceM = 30;                  % Fig1-3, Fig6 main height
c.main.windMps = 9;                     % main sea state
az = deg2rad(c.reachability.incidenceAzimuthDeg);
beam = [sind(c.scene.incidenceDeg)*cos(az);sind(c.scene.incidenceDeg)*sin(az); ...
    cosd(c.scene.incidenceDeg)];
c.geometry.rotationXYDeg = [-asind(beam(2)),atan2d(beam(1),beam(3))];
c.reachability.incidencePolarDeg = c.scene.incidenceDeg;
c.tx.trackBoard = true;                 % TX re-points at the (predicted) board centre
c.array.spotCoverage = 0.999;           % retain minimal tiles covering 99.9% of incident spot

%% Sea: directional Neumann sea driving 6-DOF board motion (100 Hz step for causal delay)
c.sea.windsMps = [3 9 12];              % RIS_float range: 3-25 m/s
c.sea.windDirectionDeg = 50;
c.sea.freezeTimeS = 55;                 % optical evaluation instant inside 60 s motion record (s)
c.ris.windAngleDeg = c.sea.windDirectionDeg;
c.ris.duration = 60; c.ris.dt = 0.01; c.ris.startTime = 25; c.ris.seed = 600;

%% Phase-modulation latency & pose prediction via RIS_delay (Requirement 3)
% Hardware latency budget in rdl_config: T_acq 5-10 ms, T_cmp 1-5 ms, T_com 1-5 ms, LC t_r 10-60 ms
c.delay.profile = 'nominal';            % 'ideal' (0 ms) | 'min' (15.2 ms) | 'nominal' (42.0 ms) | 'max' (68.9 ms)
c.delay.predictor = 'auto';             % 'ideal' | 'hold' | 'cv' | 'ca' | 'ar' | 'vff_ar' | 'harmonic' | 'auto'
c.delay.sensorRateHz = 200;             % IMU/GNSS sampling rate passed to rdl_sensor
c.delay.sensorPosStdM = 0.005;          % per-axis position noise (m), matching rdl_config
c.delay.sensorAngleStdDeg = 0.05;       % per-axis attitude noise (deg), matching rdl_config
c.delay.useSafetyValve = false;         % innovation-driven transient Sigma_eff safety valve (off by default)
c.delay.valveGateRatio = 1.5;           % activate valve when recent spot innovation > 1.5x baseline
c.delay.valveGain = 1.0;                % inflation gain on excess innovation covariance
c.delay.valveEwmaAlpha = 0.35;          % EWMA smoothing weight for recent causal errors

%% Receiver & global service-region grid (Requirement 2)
c.rx.placement = 'frozen';              % 'frozen' or 'calm'
c.rx.coneAnchor = 'edge';               % 'edge' (normal-ward + margin) or 'center' (wave-robust centre)
c.rx.carrierMargin = 0.03;              % inward direction-cosine margin for 'edge'
c.service.gridBins = 81;                % world exit direction-cosine grid resolution
c.service.maxFixedWidthPenaltyDB = 0.5; % Condition (b): fixed-R* transferability threshold (dB)
c.service.maxLocationLossDB = 3.0;      % Excess Fresnel/projection loss limit vs cone best (dB)
c.study.fovHalfAngleRad = 0.130;        % receiver FOV half-angle (rad)
c.study.samples = 8192;                 % paired Sobol jitter / pointing-error samples
c.study.turbulence = 'weak';
c.study.atmosphere = 'weak';

%% Direct optimal RIS phase synthesis (Requirement 1, replacing 19-width grid enumeration)
c.design.families = {'flat_top','robust'};
c.design.anchorPowersDBm = [20 30 42 48 56];   % operating SNR anchors for unique w*(P_t) synthesis
c.design.mergeToleranceM = 0.015;              % medoid cluster half-width tolerance (m)
c.design.optimizeExponent = false;             % true: joint 2D (w*, k*) optimization for Robust

%% Complex field: Fresnel/CZT per active tile, neighbour-ring pixel coherence
c.wave.receiverHalfWidthM = 0.60;       % map covers RX +- 5 sigma_eff + aperture
c.wave.pixelsPerRadius = 4;
c.wave.minBins = 128; c.wave.maxBins = 256;
c.wave.beamletGuardLobes = 64;
c.wave.coherentNeighbours = 2;
c.mc.photons = 3e5;                     % scattered halo packets in rp_mc

%% Independent Monte Carlo validation & rough-sea direct link
c.validation.photons = 1e6;
c.validation.seedOffset = 7919;
c.grid.bins = [100 100]; c.grid.planeScale = 1;
c.direct.photons = 2e6;
c.direct.seedOffset = 31337;
c.dynamic.chunkSize = 1e5;
c.surface.gridStep = 0.0125;
c.surface.gridHalfWidth = 3;
c.surface.marchStep = 0.02;
c.surface.rootTolerance = 2e-6;
c.surface.crestBlocking = true;
c.compress.positionM = 2e-3;
c.compress.directionCos = 2e-3;
c.capture.maxPairs = 2e6;
c.maps.halfWidthM = 0.6;
c.maps.bins = 161;

%% Post-processing (changing these never invalidates optical checkpoints)
c.metrics.powerDBm = -10:0.5:90;
c.metrics.turbulence = {'weak','weak';'strong','weak';'weak','strong';'strong','strong'};
c.metrics.order = 64;
c.metrics.policy = 'per_power';         % 'per_power': continuous direct w*(P_t); 'design_power': freeze at 30 dBm
c.metrics.designPowerDBm = 30;
c.rank.targets = [1e-3 1e-3];
c.rank.toleranceDB = 0.5;
c.rank.marginDB = 1;

%% Run control
c.run.resume = true;
c.run.parallel = true;                  % uses parfor automatically when Parallel Computing Toolbox is present

if strcmp(profile,'smoke')
    c.scene.distancesM = [10 30];
    c.sea.windsMps = 3;
    c.main.windMps = 3;
    c.design.anchorPowersDBm = [30 48];
    c.design.mergeToleranceM = 0.020;
    c.service.gridBins = 41;
    c.mc.photons = 3e4;
    c.validation.photons = 5e4;
    c.direct.photons = 5e4;
    c.dynamic.chunkSize = 2.5e4;
    c.study.samples = 512;
    c.wave.maxBins = 128;
    c.surface.gridHalfWidth = 2;
    c.metrics.order = 32;
    c.run.parallel = false;
    c.output = fullfile(paths.dynamic,'results','smoke');
    c.cache.folder = fullfile(c.output,'cache');
end
end
