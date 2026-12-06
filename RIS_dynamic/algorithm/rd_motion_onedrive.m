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
%     m.meta            provenance, NaN repair count, tilt/heave stats
%
%   Options (all optional):
%     timeRangeS        [tStart tEnd] slice in file time (default [20 80],
%                       skipping wavemaker ramp-up; clamped to file span)
%     timeScale         Froude time multiplier (default 1.0 = model-scale
%                       100 Hz high-frequency stress test; sqrt(96) for prototype)
%     positionScaleM    unit factor for Surge/Sway/Heave -> metres (default 1e-3, mm->m)
%     angleScaleRad     unit factor for Roll/Pitch/Yaw -> rad (default pi/180, deg->rad)
%     zeroOffset        true (default): subtract initial-window mean Surge/Sway/Heave
%                       so motion oscillates around calmRefCenterM
%     zeroAngleOffset   false (default): keep real static trim; true: remove mean angle
%     calmRefCenterM    3x1 calm world origin [x;y;z] (default [0;0;-0.003432249])
%     label             optional condition tag string
%
%   Physical note: OneDrive records measure a 1:96 OC5 DeepCWind semi-submersible
%   platform in JONSWAP operative / extreme irregular waves (model scale, 100 Hz,
%   10 Hz low-pass). Use as an external out-of-model 6-DOF motion stress test for
%   delay prediction and robust phase synthesis, NOT as hydrodynamic calibration
%   of the 1 m floating glass RIS in sea_wave/RIS_float.

if nargin<2 || isempty(options), options = struct(); end
assert(isfile(csvFile),'rd:OneDriveFile','OneDrive CSV not found: %s',csvFile);

opt.timeRangeS = [20 80];
opt.timeScale = 1.0;
opt.positionScaleM = 1e-3;
opt.angleScaleRad = pi/180;
opt.zeroOffset = true;
opt.zeroAngleOffset = false;
opt.calmRefCenterM = [0;0;-0.003432249];
opt.label = '';
fn = fieldnames(options);
for i = 1:numel(fn)
    opt.(fn{i}) = options.(fn{i});
end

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

% Slice requested time window (clamped safely to available record)
tRaw = raw(:,1);
validTime = isfinite(tRaw);
raw = raw(validTime,:);
tRaw = raw(:,1);
assert(numel(tRaw)>=100,'rd:OneDriveShort','Too few valid samples in %s.',csvFile);

if ~isempty(opt.timeRangeS)
    tLo = max(tRaw(1),opt.timeRangeS(1));
    tHi = min(tRaw(end),opt.timeRangeS(2));
    if tHi<=tLo+15
        tLo = tRaw(1);
        tHi = tRaw(end);
    end
    keep = tRaw>=tLo-1e-12 & tRaw<=tHi+1e-12;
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

t = (raw(:,1)-raw(1,1)).'*opt.timeScale;
% Ensure strictly increasing timestamps
[t,uniqIdx] = unique(t,'stable');
dof = dof(uniqIdx,:);
nt = numel(t);

pos = dof(:,1:3).'*opt.positionScaleM;          % 3 x nt (m)
ang = dof(:,4:6).'*opt.angleScaleRad;           % 3 x nt (rad): [roll; pitch; yaw]

if opt.zeroOffset
    pos = pos-mean(pos,2)+opt.calmRefCenterM(:);
else
    pos = pos+opt.calmRefCenterM(:);
end
if opt.zeroAngleOffset
    ang = ang-mean(ang,2);
end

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

meta = struct('file',string(csvFile),'label',string(opt.label), ...
    'regime',regime,'samples',nt,'durationS',t(end)-t(1), ...
    'sampleRateHz',1/median(diff(t)),'timeScale',opt.timeScale, ...
    'positionScaleM',opt.positionScaleM,'angleScaleRad',opt.angleScaleRad, ...
    'nanFixedCount',nanCount,'rmsTiltDeg',sqrt(mean(tiltDeg.^2)), ...
    'maxTiltDeg',max(tiltDeg),'heaveStdCm',100*std(pos(3,:)), ...
    'heaveRangeCm',100*(max(pos(3,:))-min(pos(3,:))), ...
    'waveProbesIgnored',true);

m = struct('t',t,'bottomCenter',pos,'rotationMatrix',R,'p',pos,'R',R, ...
    'source','onedrive','wind',NaN,'meta',meta);
end

function R = zyxRotation(roll,pitch,yaw)
cr = cos(roll);  sr = sin(roll);
cp = cos(pitch); sp = sin(pitch);
cy = cos(yaw);   sy = sin(yaw);
R = [cy*cp, cy*sp*sr-sy*cr, cy*sp*cr+sy*sr; ...
     sy*cp, sy*sp*sr+cy*cr, sy*sp*cr-cy*sr; ...
     -sp,   cp*sr,          cp*cr];
end
