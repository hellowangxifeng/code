function m = rd_motion_onedrive(csvFile,options)
%RD_MOTION_ONEDRIVE Load OneDrive (Niosi 2025) 6-DOF tank data into rd_motion format.
%   m = rd_motion_onedrive(csvFile)
%   m = rd_motion_onedrive(csvFile, options)
%
%   Reads ONLY Time and the 6 independent rigid-body motion channels
%   (Surge, Sway, Heave, Roll, Pitch, Yaw) from tab-delimited OneDrive
%   taut-leg semi-submersible CSV records, ignoring the duplicated
%   WaveProbe columns. Outputs a motion struct directly compatible with
%   rd_delay, rdl_pose_at, rdl_sensor and rd_scene:
%     m.t               1xN time vector (s)
%     m.bottomCenter    3xN board bottom-face centre in world frame (m)
%     m.rotationMatrix  3x3xN right-hand ZYX rotation matrix (world <- board)
%     m.p, m.R          aliases of bottomCenter and rotationMatrix for rdl_*
%     m.source          'onedrive'
%     m.meta            provenance, Froude scaling metadata, NaN repair count
%
%   Scale modes (options.scaleMode):
%     'prototype' (default)  Froude-consistent full-scale conversion for the
%                            1:96 OC5 DeepCWind tank model (scaleRatio = 96):
%                              L_full = lambda * L_model   (mm -> 0.096 m)
%                              t_full = sqrt(lambda) * t_model (~9.798x)
%                              angles unchanged (dimensionless, deg -> rad)
%                            The band-limited prototype channels (<= 1.02 Hz,
%                            native 10.21 Hz) are smoothly resampled via PCHIP
%                            onto a uniform 100 Hz grid (resampleDtS = 0.01 s)
%                            so rdl_pose_at geodesic interpolation has no 98 ms
%                            piecewise-linear kinks.
%     'model_stress'         Raw 1:96 model-scale stress test (timeScale = 1,
%                            positionScaleM = 1e-3): ~9.8x accelerated waves
%                            where 42 ms hardware latency corresponds to ~0.41 s
%                            in prototype time and wave energy extends to ~1.6 Hz.
%                            Use ONLY as an explicitly labelled extreme stress test.
%
%   Options (all optional):
%     scaleMode         'prototype' (default) | 'model_stress'
%     scaleRatio        Froude geometric scale lambda (default 96)
%     timeRangeS        [tStart tEnd] slice in raw file time (s). Defaults:
%                       [20 27.5] for 'prototype' (~73.5 s full scale, matching
%                       RIS_float 60 s records); [20 80] for 'model_stress'.
%     resampleDtS       target uniform sampling step (s) after time scaling.
%                       Default 0.01 s (100 Hz) in 'prototype', [] in 'model_stress'.
%     timeScale         explicit override (breaks Froude consistency if mismatched)
%     positionScaleM    explicit override (m per raw length unit)
%     angleScaleRad     unit factor for Roll/Pitch/Yaw -> rad (default pi/180)
%     zeroOffset        true (default): remove mean Surge/Sway/Heave offset and
%                       anchor around calmRefCenterM
%     zeroAngleOffset   false (default): keep real static trim; true: remove mean angle
%     calmRefCenterM    3x1 calm world origin [x;y;z] (default [0;0;-0.003432249])
%     label             optional condition tag string

if nargin<2 || isempty(options), options = struct(); end
assert(isfile(csvFile),'rd:OneDriveFile','OneDrive CSV not found: %s',csvFile);

opt.scaleMode = 'prototype';
opt.scaleRatio = 96;
if isfield(options,'scaleMode') && ~isempty(options.scaleMode)
    opt.scaleMode = validatestring(lower(char(options.scaleMode)),{'prototype','model_stress'});
end
if isfield(options,'scaleRatio') && ~isempty(options.scaleRatio)
    opt.scaleRatio = options.scaleRatio;
end

if strcmp(opt.scaleMode,'prototype')
    opt.timeScale = sqrt(opt.scaleRatio);
    opt.positionScaleM = opt.scaleRatio*1e-3;       % mm -> m, then * lambda
    opt.timeRangeS = [20 27.5];                     % ~73.5 s prototype record
    opt.resampleDtS = 0.01;                         % smooth 100 Hz PCHIP grid
else
    opt.timeScale = 1.0;
    opt.positionScaleM = 1e-3;                      % mm -> m (model scale)
    opt.timeRangeS = [20 80];                       % 60 s model-scale stress record
    opt.resampleDtS = [];
end
opt.angleScaleRad = pi/180;
opt.zeroOffset = true;
opt.zeroAngleOffset = false;
opt.calmRefCenterM = [0;0;-0.003432249];
opt.label = '';

fn = fieldnames(options);
for i = 1:numel(fn)
    if ~strcmp(fn{i},'scaleMode') && ~strcmp(fn{i},'scaleRatio')
        opt.(fn{i}) = options.(fn{i});
    end
end

froudeConsistent = strcmp(opt.scaleMode,'prototype') && ...
    abs(opt.positionScaleM/(opt.scaleRatio*1e-3)-1)<1e-9 && ...
    abs(opt.timeScale/sqrt(opt.scaleRatio)-1)<1e-9;

% Read tab-delimited file using only Time + 6-DOF columns (never touch WaveProbe*)
imp = detectImportOptions(csvFile,'FileType','text','Delimiter','\t', ...
    'VariableNamingRule','preserve');
reqCols = {'Time','Surge','Sway','Heave','Roll','Pitch','Yaw'};
missing = reqCols(~ismember(reqCols,imp.VariableNames));
assert(isempty(missing),'rd:OneDriveColumns', ...
    'Missing required 6-DOF columns in %s: %s',csvFile,strjoin(missing,', '));
imp.SelectedVariableNames = reqCols;
T = readtable(csvFile,imp);

raw = [T.Time,T.Surge,T.Sway,T.Heave,T.Roll,T.Pitch,T.Yaw];
if ~isnumeric(raw)
    raw = str2double(string(raw));
end

% Slice requested raw-file time window (with +/- 0.5 s pad for boundary-free PCHIP)
tRaw = raw(:,1);
validTime = isfinite(tRaw);
raw = raw(validTime,:);
tRaw = raw(:,1);
assert(numel(tRaw)>=100,'rd:OneDriveShort','Too few valid samples in %s.',csvFile);

tLo = tRaw(1);
tHi = tRaw(end);
if ~isempty(opt.timeRangeS)
    tLo = max(tRaw(1),opt.timeRangeS(1));
    tHi = min(tRaw(end),opt.timeRangeS(2));
    if tHi<=tLo+0.5
        tLo = tRaw(1);
        tHi = tRaw(end);
    end
    pad = 0.5;
    keep = tRaw>=max(tRaw(1),tLo-pad)-1e-12 & tRaw<=min(tRaw(end),tHi+pad)+1e-12;
    raw = raw(keep,:);
end

% Clean NaNs in the 6-DOF channels via linear interpolation
dof = raw(:,2:7);
nanMask = ~isfinite(dof);
nanCount = nnz(nanMask);
if nanCount>0
    dof = fillmissing(dof,'linear',1,'EndValues','nearest');
end
assert(all(isfinite(dof),'all'),'rd:OneDriveNaN','Unrepairable NaN in %s.',csvFile);

[tFile,uniqIdx] = unique(raw(:,1).','stable');
dof = dof(uniqIdx,:);
tScaled = (tFile-tLo)*opt.timeScale;
tStartOut = 0;
tEndOut = (tHi-tLo)*opt.timeScale;

nativeRateHz = 1/median(diff(tScaled));
posNativeAll = dof(:,1:3).'*opt.positionScaleM;          % 3 x N_raw (m)
angNativeAll = unwrap(dof(:,4:6).'*opt.angleScaleRad,[],2); % 3 x N_raw (rad)

inWin = tScaled>=tStartOut-1e-12 & tScaled<=tEndOut+1e-12;
tNative = tScaled(inWin)-tStartOut;
posNative = posNativeAll(:,inWin);
angNative = angNativeAll(:,inWin);

% Apply identical static zero offset to both native knots and resampled truth
if opt.zeroOffset
    posOffset = mean(posNative,2)-opt.calmRefCenterM(:);
else
    posOffset = -opt.calmRefCenterM(:);
end
posNativeAll = posNativeAll-posOffset;
posNative = posNative-posOffset;

if opt.zeroAngleOffset
    angOffset = mean(angNative,2);
    angNativeAll = angNativeAll-angOffset;
    angNative = angNative-angOffset;
end

nNat = numel(tNative);
RNative = zeros(3,3,nNat);
for k = 1:nNat
    RNative(:,:,k) = zyxRotation(angNative(1,k),angNative(2,k),angNative(3,k));
end
native = struct('t',tNative,'p',posNative,'ang',angNative,'R',RNative, ...
    'sampleRateHz',nativeRateHz);

% Full-record smooth trajectory (used ONLY for ground-truth evaluation;
% rd_delay uses m.native truncated strictly to t <= t_cut before any PCHIP)
if ~isempty(opt.resampleDtS) && opt.resampleDtS>0 && median(diff(tScaled))>opt.resampleDtS*1.05
    t = tStartOut:opt.resampleDtS:tEndOut;
    pos = interp1(tScaled.',posNativeAll.',t.','pchip').';
    ang = interp1(tScaled.',angNativeAll.',t.','pchip').';
else
    t = tNative;
    pos = posNative;
    ang = angNative;
end
nt = numel(t);

R = zeros(3,3,nt);
tiltDeg = zeros(1,nt);
for k = 1:nt
    Rk = zyxRotation(ang(1,k),ang(2,k),ang(3,k));
    R(:,:,k) = Rk;
    tiltDeg(k) = acosd(max(-1,min(1,Rk(3,3))));
end

[~,stem] = fileparts(csvFile);
regime = "operative";
if contains(upper(stem),'_EX_') || contains(lower(csvFile),'extreme')
    regime = "extreme";
end
if isempty(opt.label)
    opt.label = stem;
end

equivFactor = 1.0;
if strcmp(opt.scaleMode,'model_stress')
    equivFactor = sqrt(opt.scaleRatio);
end

meta = struct('file',string(csvFile),'label',string(opt.label), ...
    'regime',regime,'scaleMode',string(opt.scaleMode), ...
    'froudeScaleRatio',opt.scaleRatio,'froudeConsistent',froudeConsistent, ...
    'equivalentProtoHorizonFactor',equivFactor, ...
    'samples',nt,'nativeSamples',nNat,'durationS',t(end)-t(1), ...
    'nativeSampleRateHz',nativeRateHz,'sampleRateHz',1/median(diff(t)), ...
    'timeScale',opt.timeScale,'positionScaleM',opt.positionScaleM, ...
    'angleScaleRad',opt.angleScaleRad,'nanFixedCount',nanCount, ...
    'rmsTiltDeg',sqrt(mean(tiltDeg.^2)),'maxTiltDeg',max(tiltDeg), ...
    'surgeStdM',std(pos(1,:)),'heaveStdM',std(pos(3,:)), ...
    'heaveRangeM',max(pos(3,:))-min(pos(3,:)), ...
    'waveProbesIgnored',true);

m = struct('t',t,'bottomCenter',pos,'rotationMatrix',R,'p',pos,'R',R, ...
    'native',native,'source','onedrive','wind',NaN,'meta',meta);
end

function R = zyxRotation(roll,pitch,yaw)
cr = cos(roll);  sr = sin(roll);
cp = cos(pitch); sp = sin(pitch);
cy = cos(yaw);   sy = sin(yaw);
R = [cy*cp, cy*sp*sr-sy*cr, cy*sp*cr+sy*sr; ...
     sy*cp, sy*sp*sr+cy*cr, sy*sp*cr-cy*sr; ...
     -sp,   cp*sr,          cp*cr];
end
