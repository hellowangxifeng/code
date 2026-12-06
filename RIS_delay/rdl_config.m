function c = rdl_config()
%RDL_CONFIG Latency budget, pose sensor and predictor settings of RIS_delay.
%   c = rdl_config() returns the defaults used by every rdl_* function.
%   All latency vectors are [min nominal max] in milliseconds:
%     acquireMs     RIS pose acquisition (IMU/GNSS read-out + filtering), 5-10 ms
%     computeMs     phase computation on the controller (measure it, see README)
%     commMs        LC driver communication, 1-5 ms
%     lcResponseMs  LC 10-90 % switching time, 10-60 ms
%   The prediction horizon and update period derived from them are given
%   by rdl_latency. Edit the returned structure, then pass it on.

%% Latency budget (ms): [min nominal max]
c.latency.acquireMs    = [5 7.5 10];
c.latency.computeMs    = [1 3 5];      % closed-form phase (RIS_dynamic rd_phase type)
c.latency.commMs       = [1 3 5];
c.latency.lcResponseMs = [10 35 60];   % 10 % -> 90 % switching time of the LC layer
c.latency.lcModel      = 'first_order';% 'first_order' (exponential) or 'linear' (ramp)
c.latency.updateMs     = [];           % LC update period; [] = the 10-90 % time of each case

%% Pose sensor (simulated on top of the six-DOF motion record)
c.sensor.rateHz         = 200;         % pose samples per second
c.sensor.angleNoiseDeg  = 0.05;        % per-axis attitude noise (1 sigma)
c.sensor.positionNoiseM = 0.005;       % per-axis position noise (1 sigma)

%% Pose predictor (rdl_predict)
c.predict.method          = 'auto';    % 'hold','cv','ca','ar','vff_ar','harmonic','auto'
c.predict.polyWindowS     = 0.10;      % fit window of the 'cv' / 'ca' polynomial
c.predict.arOrder         = 8;         % AR order per pose component
c.predict.arWindowS       = 6;         % AR fit window (s)
c.predict.arStepS         = 0.01;      % AR resampling step (s)
c.predict.ridge           = 1e-6;      % relative ridge of the least-squares fits
c.predict.vffLambdaMax    = 0.998;     % stationary forgetting factor of 'vff_ar' (~5 s memory)
c.predict.vffLambdaMin    = 0.975;     % fast-forgetting floor during sudden/rogue waves (~0.40 s)
c.predict.vffRecentS      = 0.35;      % recent causal window (s) monitored for innovation burst
c.predict.vffSensitivity  = 2.5;       % innovation-ratio scale for forgetting-factor drop
c.predict.harmonicBandHz  = [0.05 1.0];% frequency band of the harmonic bank
c.predict.harmonicCount   = 24;        % number of harmonic frequencies
c.predict.harmonicWindowS = 20;        % harmonic fit window (s)
c.predict.autoCandidates  = {'cv','ca','ar','vff_ar'};
c.predict.autoWindowS     = 10;        % recent history used to rank candidates
c.predict.autoTests       = 8;         % back-tests per candidate inside that window
c.predict.leverM          = 30;        % angle error x lever + position error = spot error (m)

%% Innovation-driven effective-jitter safety valve (rdl_effective_jitter)
c.safetyValve.gateRatio   = 1.5;       % activate when recent spot innovation > gateRatio * steady pred
c.safetyValve.gain        = 1.0;       % inflation gain applied to excess innovation covariance
c.safetyValve.ewmaAlpha   = 0.35;      % EWMA smoothing weight for online recent innovation covariance

%% Back-test on a motion record (rdl_backtest)
c.backtest.startS  = 8;                % first prediction instant (needs history)
c.backtest.strideS = 0.25;             % spacing of prediction instants

%% Motion source for main_ris_delay
c.motion.windsMps = [3 9 12];
c.motion.dt       = 0.01;              % saved-sample step of RIS_float (s)
c.motion.duration = 60;                % record length (s)
c.motion.useSynthetic = false;         % true: no sea_wave call, synthetic harmonic motion

%% Receiver-plane mapping (rdl_jacobian, rdl_effective_jitter)
c.geometry.incidenceDeg   = 40;        % water-side incidence of the TX axis (RIS_dynamic)
c.geometry.azimuthDeg     = atan2d(-sqrt(2),1);   % RIS_phase incidence azimuth (-54.7 deg)
c.geometry.exitQ          = [0.258 -0.462];        % board-local exit direction cosines of the RX
c.geometry.topOffsetM     = 0.01;      % exit point above the lower-face centre (glass)
c.geometry.distancesM     = [10 20 30 50];
c.geometry.positionSigmaM = 0.080;     % receiver position jitter (per axis)
c.optics.nWater = 1.33; c.optics.nAir = 1;

c.seed = 2026;
c.output = fullfile(fileparts(mfilename('fullpath')),'results');
end
