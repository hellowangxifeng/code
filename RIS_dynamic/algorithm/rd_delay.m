function varargout = rd_delay(action,varargin)
%RD_DELAY Strictly causal bridge from RIS_dynamic to RIS_delay (rdl_*).
%   lat = rd_delay('latency',c,profile)
%   [pred,stats] = rd_delay('predict',c,m,evalTimeS,profile,method)
%   jit = rd_delay('jitter',c,gDesign,base,target,z,lat,poseCov,rateCov,innovCov)
%   tbl = rd_delay('summary',c)
%
%   All latency, pose-prediction, Jacobian and effective-jitter calculations
%   delegate directly to RIS_delay (rdl_config, rdl_latency, rdl_sensor,
%   rdl_pose_at, rdl_predict, rdl_jacobian, rdl_effective_jitter), while
%   enforcing two strict statistical guarantees:
%     1. Strict causality: the motion record m (and raw m.native knots when
%        present, e.g. 10.2 Hz Froude-scaled OneDrive data) is truncated
%        strictly to t <= t_meas (and t <= t_cut at every backtest instant)
%        BEFORE any PCHIP resampling, sensor sampling, or prediction, so no
%        future knot after the causal cut can ever leak via interpolation.
%        Evaluation truth at evalTimeS still uses the full-record trajectory.
%     2. Out-of-sample covariance: candidate selection ('auto') and 6x6
%        residual covariance estimation use disjoint causal time windows and
%        evaluate both position and attitude truth at the exact same instant
%        t_target = t_cut + h (>= 80 validation points).
switch lower(action)
    case 'latency'
        varargout{1} = queryLatency(varargin{:});
    case 'predict'
        [varargout{1},varargout{2}] = causalPredict(varargin{:});
    case 'jitter'
        varargout{1} = effectiveJitter(varargin{:});
    case 'summary'
        varargout{1} = delaySummaryTable(varargin{:});
    otherwise
        error('rd:DelayAction','Unknown rd_delay action "%s".',action);
end
end

function cd = makeDelayConfig(c)
cd = rdl_config();
if isfield(c,'delay')
    if isfield(c.delay,'sensorRateHz'), cd.sensor.rateHz = c.delay.sensorRateHz; end
    if isfield(c.delay,'sensorPosStdM'), cd.sensor.positionNoiseM = c.delay.sensorPosStdM; end
    if isfield(c.delay,'sensorAngleStdDeg'), cd.sensor.angleNoiseDeg = c.delay.sensorAngleStdDeg; end
    if isfield(c.delay,'predictor') && ~strcmpi(c.delay.predictor,'ideal')
        cd.predict.method = lower(c.delay.predictor);
    end
end
% Fit windows sized for a 60 s record (55 s causal prefix); shortened automatically for brief records
cd.predict.arWindowS = 6.0;
cd.predict.harmonicWindowS = 12.0;
cd.predict.harmonicBandHz = [0.05 1.25];
cd.predict.harmonicCount = 20;
cd.predict.ridge = 1e-3;
cd.predict.autoCandidates = {'cv','ca','ar','vff_ar','harmonic'};
if isfield(c,'delay')
    if isfield(c.delay,'valveGateRatio'), cd.safetyValve.gateRatio = c.delay.valveGateRatio; end
    if isfield(c.delay,'valveGain'), cd.safetyValve.gain = c.delay.valveGain; end
    if isfield(c.delay,'valveEwmaAlpha'), cd.safetyValve.ewmaAlpha = c.delay.valveEwmaAlpha; end
end
cd.geometry.incidenceDeg = c.scene.incidenceDeg;
cd.geometry.azimuthDeg = c.reachability.incidenceAzimuthDeg;
cd.geometry.topOffsetM = c.ris.thickness;
cd.geometry.positionSigmaM = c.study.positionSigmaM;
cd.optics.nWater = c.optics.nWater;
cd.optics.nAir = c.optics.nAir;
cd.seed = c.ris.seed+901;
end

function lat = queryLatency(c,profile)
if nargin<2 || isempty(profile)
    profile = c.delay.profile;
end
profile = lower(profile);
if strcmp(profile,'ideal')
    lat = struct('case','ideal','profile','ideal','acquireMs',0,'computeMs',0, ...
        'commMs',0,'driveDelayMs',0,'updateMs',0,'horizonMs',0,'horizonS',0, ...
        'windowMs',[0 0],'holdS',0);
    return
end
cd = makeDelayConfig(c);
L = rdl_latency(cd);
idx = find(strcmp({L.case},profile),1);
assert(~isempty(idx),'rd:LatencyProfile','Unknown latency profile "%s".',profile);
lat = L(idx);
lat.profile = lat.case;
end

function [pred,stats] = causalPredict(c,m,evalTimeS,profile,method)
if nargin<4 || isempty(profile), profile = c.delay.profile; end
if nargin<5 || isempty(method), method = c.delay.predictor; end
method = lower(method);
lat = queryLatency(c,profile);
horizonS = lat.horizonS;

mFull = toRdlMotion(m);
truthEval = rdl_pose_at(mFull,evalTimeS);

if horizonS<=1e-9 || strcmp(method,'ideal')
    % Causal rate covariance up to evalTimeS
    idx0 = find(mFull.t<=evalTimeS+1e-12);
    rateCov = causalRateCovariance(sliceMotion(mFull,idx0));
    pred = struct('method','ideal','selectedMethod','ideal','evalTimeS',evalTimeS, ...
        'measTimeS',evalTimeS,'sampleTimeS',evalTimeS,'horizonS',0,'nominalHorizonS',0, ...
        'p',truthEval.p(:),'R',truthEval.R,'trueP',truthEval.p(:),'trueR',truthEval.R, ...
        'posErrorM',0,'angleErrorDeg',0,'errorVec6',zeros(6,1));
    stats = struct('poseCov',zeros(6,6),'rateCov',rateCov,'recentInnovCov',zeros(6,6), ...
        'rmsPosM',0,'rmsAngleDeg',0,'selectedMethod','ideal','selectionSamples',0, ...
        'covSamples',0,'covSpanS',0,'valStrideS',0);
    return
end

% STRICT CAUSALITY:
%   - When raw native knots m.native exist with coarser spacing (> 0.015 s,
%     e.g. 10.2 Hz Froude-prototype OneDrive data), truncate m.native strictly
%     to t <= tMeas BEFORE any PCHIP resampling, and ALSO re-truncate m.native
%     strictly to t <= t_cut at every backtest instant so no future knot can
%     leak through PCHIP endpoints or slopes.
%   - Otherwise (dense 100 Hz records such as RIS_float), truncate mFull to
%     m.t <= tMeas BEFORE rdl_sensor.
tMeas = evalTimeS-horizonS;
cd = makeDelayConfig(c);
useNative = isfield(m,'native') && isstruct(m.native) && ...
    isfield(m.native,'t') && isfield(m.native,'p') && isfield(m.native,'ang') && ...
    numel(m.native.t)>=20 && median(diff(m.native.t))>0.015;

if useNative
    idxNat = find(m.native.t<=tMeas+1e-12);
    assert(numel(idxNat)>=20 && m.native.t(idxNat(end))-m.native.t(1)>=6.0, ...
        'rd:CausalHistory','Insufficient causal native history before t_meas = %.3f s.',tMeas);
    natCausal = sliceNative(m.native,idxNat);
    rateCov = causalRateCovariance(natCausal);
    mTruthCausal = resampleNativeCausal(natCausal,0.01);

    % Deterministic causal sensor noise table indexed strictly from natCausal.t(1);
    % draw 6xN in one call so both position and attitude noise at index k are
    % invariant to record length numel(tGrid).
    tGrid = natCausal.t(1):1/cd.sensor.rateHz:natCausal.t(end);
    stream = RandStream('mt19937ar','Seed',cd.seed);
    noiseAll = randn(stream,6,numel(tGrid));
    noiseP = cd.sensor.positionNoiseM*noiseAll(1:3,:);
    noiseRot = deg2rad(cd.sensor.angleNoiseDeg)*noiseAll(4:6,:);

    spanS = natCausal.t(end)-natCausal.t(1);
    tStartCausal = natCausal.t(1);
    tEndCausal = natCausal.t(end);
else
    idxCausal = find(mFull.t<=tMeas+1e-12);
    assert(numel(idxCausal)>=20 && mFull.t(idxCausal(end))-mFull.t(1)>=6.0, ...
        'rd:CausalHistory','Insufficient causal history before t_meas = %.3f s.',tMeas);
    mCausal = sliceMotion(mFull,idxCausal);
    meas = rdl_sensor(cd,mCausal);      % strictly on [mCausal.t(1), mCausal.t(end)] <= tMeas!
    rateCov = causalRateCovariance(mCausal);

    spanS = mCausal.t(end)-mCausal.t(1);
    tStartCausal = mCausal.t(1);
    tEndCausal = mCausal.t(end);
end

% Split [tMinFit, tEndCausal - h] into DISJOINT selection vs covariance windows:
%   Window 1 (earlier half): rank candidates if method == 'auto'
%   Window 2 (later half, strictly after Window 1 + h): estimate out-of-sample 6x6 poseCov
% On 60 s records (t* = 55 s), stride 0.20-0.25 s across ~23 s per half covers multiple
% wave periods with reduced temporal autocorrelation; brief synthetic records fall back cleanly.
if spanS<25
    cd.predict.arWindowS = min(cd.predict.arWindowS,4.0);
    cd.predict.harmonicWindowS = min(cd.predict.harmonicWindowS,6.0);
    tMinFit = tStartCausal+max(cd.predict.arWindowS,4.0);
    selStride = 0.08;
    valStride = 0.05;
else
    tMinFit = tStartCausal+max(cd.predict.arWindowS,8.0);
    selStride = 0.25;
    valStride = 0.20;
end
tMaxCut = tEndCausal-horizonS-1e-9;
assert(tMaxCut>tMinFit+1.0,'rd:BacktestSpan','Causal record too short for split validation.');

if strcmp(method,'auto')
    tSplit = 0.5*(tMinFit+tMaxCut);
    selCuts = tMinFit:selStride:(tSplit-horizonS);
    valCuts = (tSplit+horizonS):valStride:tMaxCut;
    if numel(selCuts)<10 || numel(valCuts)<20
        selCuts = linspace(tMinFit,tSplit-horizonS,max(12,numel(selCuts)));
        valCuts = linspace(tSplit+horizonS,tMaxCut,max(30,numel(valCuts)));
    end
    candidates = cd.predict.autoCandidates;
    bestScore = Inf;
    selectedMethod = 'ar';
    if useNative
        selWindows = buildNativeBacktestWindows(cd,natCausal,mTruthCausal,tGrid,noiseP,noiseRot,selCuts,horizonS);
        for ic = 1:numel(candidates)
            [~,rmsP,rmsA] = evaluateNativeWindows(cd,selWindows,candidates{ic});
            sc = cd.predict.leverM*deg2rad(rmsA)+rmsP;
            if sc<bestScore
                bestScore = sc;
                selectedMethod = candidates{ic};
            end
        end
    else
        for ic = 1:numel(candidates)
            [~,rmsP,rmsA] = evaluateWindowErrors(cd,meas,mCausal,selCuts,horizonS,candidates{ic});
            sc = cd.predict.leverM*deg2rad(rmsA)+rmsP;
            if sc<bestScore
                bestScore = sc;
                selectedMethod = candidates{ic};
            end
        end
    end
    nSel = numel(selCuts);
else
    selectedMethod = method;
    valCuts = tMinFit:valStride:tMaxCut;
    nSel = 0;
end

if useNative
    valWindows = buildNativeBacktestWindows(cd,natCausal,mTruthCausal,tGrid,noiseP,noiseRot,valCuts,horizonS);
    [errsVal,rmsPos,rmsAng] = evaluateNativeWindows(cd,valWindows,selectedMethod);
    keepSpan = max([cd.predict.arWindowS,cd.predict.harmonicWindowS])+0.5;
    subFinal = buildCausalSensorWindow(natCausal,tGrid,noiseP,noiseRot,tMeas,keepSpan);
    outPred = rdl_predict(cd,subFinal,evalTimeS,selectedMethod);
    sampleTimeS = subFinal.t(end);
else
    [errsVal,rmsPos,rmsAng] = evaluateWindowErrors(cd,meas,mCausal,valCuts,horizonS,selectedMethod);
    % Predict evalTimeS from all available causal sensor samples (meas.t(end) <= tMeas)
    outPred = rdl_predict(cd,meas,evalTimeS,selectedMethod);
    sampleTimeS = meas.t(end);
end

nVal = size(errsVal,2);
poseCov = (errsVal*errsVal.')/max(1,nVal);
recentInnovCov = ewmaInnovationCov(errsVal,cd.safetyValve.ewmaAlpha);

dP = outPred.p(:)-truthEval.p(:);
dRot = rdl_so3_log(truthEval.R.'*outPred.R);

pred = struct('method',method,'selectedMethod',selectedMethod,'evalTimeS',evalTimeS, ...
    'measTimeS',tMeas,'sampleTimeS',sampleTimeS,'horizonS',evalTimeS-sampleTimeS, ...
    'nominalHorizonS',horizonS,'p',outPred.p(:),'R',outPred.R, ...
    'trueP',truthEval.p(:),'trueR',truthEval.R,'posErrorM',norm(dP), ...
    'angleErrorDeg',rad2deg(norm(dRot)),'errorVec6',[dP;dRot]);
stats = struct('poseCov',poseCov,'rateCov',rateCov,'recentInnovCov',recentInnovCov, ...
    'rmsPosM',rmsPos,'rmsAngleDeg',rmsAng,'selectedMethod',selectedMethod, ...
    'selectionSamples',nSel,'covSamples',nVal, ...
    'covSpanS',valCuts(end)-valCuts(1),'valStrideS',valStride);
end

function [errs,rmsPosM,rmsAngleDeg] = evaluateWindowErrors(cd,meas,mCausal,cutTimes,horizonS,method)
keepSpan = max([cd.predict.arWindowS,cd.predict.harmonicWindowS])+0.5;
nCuts = numel(cutTimes);
errs = zeros(6,nCuts);
used = 0;
for k = 1:nCuts
    i = find(meas.t<=cutTimes(k),1,'last');
    if isempty(i) || i<4, continue; end
    tTarget = meas.t(i)+horizonS;
    if tTarget>mCausal.t(end), continue; end
    i0 = find(meas.t>=meas.t(i)-keepSpan,1,'first');
    sub = struct('t',meas.t(i0:i),'p',meas.p(:,i0:i),'R',meas.R(:,:,i0:i));
    % Both position and attitude truth evaluated at the EXACT same instant tTarget
    truth = rdl_pose_at(mCausal,tTarget);
    pr = rdl_predict(cd,sub,tTarget,method);
    used = used+1;
    errs(:,used) = [pr.p(:)-truth.p(:);rdl_so3_log(truth.R.'*pr.R)];
end
errs = errs(:,1:used);
rmsPosM = sqrt(mean(sum(errs(1:3,:).^2,1)));
rmsAngleDeg = rad2deg(sqrt(mean(sum(errs(4:6,:).^2,1))));
end

function rateCov = causalRateCovariance(mCausal)
nt = numel(mCausal.t);
if nt<3
    rateCov = zeros(6,6);
    return
end
dt = diff(mCausal.t);
vel = zeros(6,nt-1);
vel(1:3,:) = diff(mCausal.p,1,2)./dt;
for k = 1:nt-1
    vel(4:6,k) = rdl_so3_log(mCausal.R(:,:,k).'*mCausal.R(:,:,k+1))/dt(k);
end
vc = vel-mean(vel,2);
rateCov = (vc*vc.')/max(1,nt-2);
end

function S = ewmaInnovationCov(errs,alpha)
% Strictly causal exponentially weighted covariance of recent validation residuals.
n = size(errs,2);
if n==0
    S = zeros(6,6);
    return
end
if nargin<2 || isempty(alpha), alpha = 0.35; end
S = errs(:,1)*errs(:,1).';
for k = 2:n
    S = (1-alpha)*S+alpha*(errs(:,k)*errs(:,k).');
end
S = 0.5*(S+S.');
end

function jit = effectiveJitter(c,gDesign,base,target,z,lat,poseCov,rateCov,innovCov)
if nargin<9, innovCov = []; end
cd = makeDelayConfig(c);
% Align rdl_jacobian's incident TX ray with the actual tracked TX direction gDesign.dTx
dTx = gDesign.dTx(:);
cd.geometry.incidenceDeg = acosd(max(-1,min(1,dTx(3))));
cd.geometry.azimuthDeg = atan2d(dTx(2),dTx(1));
pSteer = rd_phase(c,gDesign,base,'steering',0,target);
bCentroid = pSteer.gradientOverK0(1,:).';
if isfield(gDesign,'rxPlaneZ') && ~isempty(gDesign.rxPlaneZ)
    rxPlaneZ = gDesign.rxPlaneZ;
else
    g0 = wris_reference(c);
    Zc = g0.pRis(3)+c.ris.thickness*c.optics.screenFraction;
    rxPlaneZ = Zc+z;
end
% Fixed world-frame RX plane Z = Zc + z: pass z_eff so rdl_jacobian's
% Z = p(3) + topOffsetM + z_eff lands on the exact fixed plane rxPlaneZ.
zEff = rxPlaneZ-gDesign.pRis(3)-c.ris.thickness;
assert(zEff>0,'rd:RxBelowBoard', ...
    'Fixed RX plane Z = %.3f m is not above board top %.3f m.',rxPlaneZ,gDesign.pRis(3)+c.ris.thickness);
[J,~,jInfo] = rdl_jacobian(cd,gDesign.RRis,gDesign.pRis,zEff,bCentroid);
rj = rdl_effective_jitter(cd,J,poseCov,rateCov,lat.holdS,innovCov);
svDeg = svd(J(:,4:6))*deg2rad(1);

jit = struct('jacobian',J,'planeZ',jInfo.planeZ,'zEffectiveM',zEff, ...
    'attitudeSensitivityCmPerDeg',100*svDeg(:).', ...
    'sigmaBaseM',c.study.positionSigmaM, ...
    'sigmaPredM',sqrt(max(0,0.5*rj.parts.prediction)), ...
    'sigmaDriftM',sqrt(max(0,0.5*rj.parts.drift)), ...
    'sigmaValveM',sqrt(max(0,0.5*rj.parts.valve)), ...
    'valve',rj.valve, ...
    'sigmaIsoM',rj.sigmaIsoM,'sigmaMaxM',rj.sigmaMaxM, ...
    'covBase',(c.study.positionSigmaM^2)*eye(2), ...
    'covPred',J*poseCov*J.','covDrift',J*rateCov*J.'*(lat.holdS^2/12), ...
    'covEff',rj.cov);
end

function tbl = delaySummaryTable(c)
winds = c.sea.windsMps;
profiles = {'min','nominal','max'};
predictors = {'hold','cv','ca','ar','vff_ar','harmonic','auto'};
g0 = wris_reference(c);
g0.hIn = c.ris.thickness*c.optics.screenFraction;
g0.hOut = c.ris.thickness-g0.hIn;
g0.zTop = c.ris.thickness;
Zc = g0.pRis(3)+g0.hIn;
zMain = c.main.distanceM;
Z = Zc+zMain;

rows = cell(numel(winds)*numel(profiles)*numel(predictors),1);
idx = 0;
for iw = 1:numel(winds)
    m = rd_motion(c,winds(iw),c.ris.seed);
    [~,kFreeze] = min(abs(m.t-c.sea.freezeTimeS));
    tEval = m.t(kFreeze);
    pTrue = m.bottomCenter(:,kFreeze);
    RTrue = m.rotationMatrix(:,:,kFreeze);
    dTx = g0.dTx; RTx = g0.RTx;
    if c.tx.trackBoard
        dTx = (pTrue-g0.pTx)/norm(pTrue-g0.pTx);
        RTx = alignVectors(g0.dTx,dTx)*g0.RTx;
    end
    gTrue = rp_geometry(c,struct('t',tEval,'rotationMatrix',RTrue,'bottomCenter',pTrue), ...
        struct('position',g0.pTx,'direction',dTx,'rotation',RTx), ...
        struct('position',[pTrue(1:2);Z],'nominal',[pTrue(1:2);Z]),1);
    gTrue.rxPlaneZ = Z;
    baseTrue = rd_active_tiles(c,gTrue);
    q0 = rd_rx_direction(c,baseTrue);
    [targetMain,~] = rp_carrier_landing(c,gTrue,[0 0],q0);
    budgetIdeal = rd_link_budget(c,gTrue,baseTrue,targetMain,[], ...
        (c.study.positionSigmaM^2)*eye(2),c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
    pReqIdealDBm = solveTargetDBm(c,budgetIdeal,'robust','op',c.rank.targets(2));

    for ip = 1:numel(profiles)
        lat = queryLatency(c,profiles{ip});
        for im = 1:numel(predictors)
            [pred,st] = causalPredict(c,m,tEval,profiles{ip},predictors{im});
            jit = effectiveJitter(c,gTrue,baseTrue,targetMain,zMain,lat,st.poseCov,st.rateCov);
            budgetDelay = rd_link_budget(c,gTrue,baseTrue,targetMain,[],jit.covEff, ...
                c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
            pReqDelayDBm = solveTargetDBm(c,budgetDelay,'robust','op',c.rank.targets(2));
            idx = idx+1;
            rows{idx} = table(winds(iw),string(profiles{ip}),lat.horizonMs, ...
                string(predictors{im}),string(st.selectedMethod),st.covSamples, ...
                100*st.rmsPosM,st.rmsAngleDeg,100*pred.posErrorM,pred.angleErrorDeg, ...
                100*jit.sigmaIsoM,pReqDelayDBm,pReqDelayDBm-pReqIdealDBm, ...
                'VariableNames',{'windMps','latencyProfile','horizonMs','predictor', ...
                'selectedMethod','covSamples','rmsPosErrorCm','rmsAngleErrorDeg', ...
                'freezePosErrorCm','freezeAngleErrorDeg','sigmaEffCm', ...
                'modelPreqOP_dBm','powerPenaltyDB'});
        end
    end
end
tbl = vertcat(rows{:});
end

function dBm = solveTargetDBm(c,budget,family,metric,targetRisk)
lo = -5; hi = 90;
solHi = rd_optimal_width(c,budget,family,metric,10^(hi/10)/1000);
rHi = solHi.predictedOP(1);
if strcmp(metric,'aber'), rHi = solHi.predictedABER(1); end
if rHi>targetRisk, dBm = Inf; return; end
for it = 1:26
    mid = 0.5*(lo+hi);
    sol = rd_optimal_width(c,budget,family,metric,10^(mid/10)/1000);
    r = sol.predictedOP(1);
    if strcmp(metric,'aber'), r = sol.predictedABER(1); end
    if r<=targetRisk, hi = mid; else, lo = mid; end
end
dBm = hi;
end

function mOut = toRdlMotion(m)
if isfield(m,'R') && isfield(m,'p')
    mOut = struct('t',reshape(m.t,1,[]),'p',m.p,'R',m.R);
else
    mOut = struct('t',reshape(m.t,1,[]),'p',m.bottomCenter,'R',m.rotationMatrix);
end
end

function sub = sliceMotion(m,idx)
sub = struct('t',m.t(idx),'p',m.p(:,idx),'R',m.R(:,:,idx));
end

function nat = sliceNative(n,idx)
nat = struct('t',reshape(n.t(idx),1,[]),'p',n.p(:,idx),'ang',n.ang(:,idx));
if isfield(n,'R') && ~isempty(n.R)
    nat.R = n.R(:,:,idx);
else
    nat.R = zyxRotationBatch(nat.ang);
end
end

function mDense = resampleNativeCausal(nat,dt)
t = nat.t(1):dt:nat.t(end);
p = interp1(nat.t.',nat.p.',t.','pchip').';
ang = interp1(nat.t.',nat.ang.',t.','pchip').';
R = zyxRotationBatch(ang);
mDense = struct('t',t,'p',p,'R',R);
end

function wins = buildNativeBacktestWindows(cd,natCausal,mTruthCausal,tGrid,noiseP,noiseRot,cutTimes,horizonS)
keepSpan = max([cd.predict.arWindowS,cd.predict.harmonicWindowS])+0.5;
nCuts = numel(cutTimes);
wins = repmat(struct('sub',[],'tTarget',0,'truth',[]),nCuts,1);
used = 0;
for k = 1:nCuts
    sub = buildCausalSensorWindow(natCausal,tGrid,noiseP,noiseRot,cutTimes(k),keepSpan);
    if isempty(sub) || numel(sub.t)<4, continue; end
    % Target = cut + h (not last knot + h): the history ends at the last native
    % knot <= cut, so each back-test sees the same knot gap (0..native step) as
    % the final prediction from t_meas, and poseCov matches its true horizon.
    tTarget = cutTimes(k)+horizonS;
    if tTarget>mTruthCausal.t(end), continue; end
    used = used+1;
    wins(used).sub = sub;
    wins(used).tTarget = tTarget;
    wins(used).truth = rdl_pose_at(mTruthCausal,tTarget);
end
wins = wins(1:used);
end

function [errs,rmsPosM,rmsAngleDeg] = evaluateNativeWindows(cd,wins,method)
nW = numel(wins);
errs = zeros(6,nW);
for k = 1:nW
    pr = rdl_predict(cd,wins(k).sub,wins(k).tTarget,method);
    truth = wins(k).truth;
    errs(:,k) = [pr.p(:)-truth.p(:);rdl_so3_log(truth.R.'*pr.R)];
end
rmsPosM = sqrt(mean(sum(errs(1:3,:).^2,1)));
rmsAngleDeg = rad2deg(sqrt(mean(sum(errs(4:6,:).^2,1))));
end

function sub = buildCausalSensorWindow(natCausal,tGrid,noiseP,noiseRot,tCut,keepSpan)
% Strictly causal sensor synthesis: truncate native knots to t <= tCut BEFORE
% PCHIP resampling, ending strictly at the last native knot tLast <= tCut.
iNat = find(natCausal.t<=tCut+1e-12,1,'last');
if isempty(iNat) || iNat<4
    sub = [];
    return
end
tLast = natCausal.t(iNat);
iNat0 = find(natCausal.t>=tLast-keepSpan-1.0,1,'first');
if isempty(iNat0) || (iNat-iNat0+1)<4
    iNat0 = 1;
end
tKnots = natCausal.t(iNat0:iNat);
pKnots = natCausal.p(:,iNat0:iNat);
aKnots = natCausal.ang(:,iNat0:iNat);

iS1 = find(tGrid<=tLast+1e-12,1,'last');
iS0 = find(tGrid>=max(tKnots(1),tLast-keepSpan)-1e-12,1,'first');
if isempty(iS1) || isempty(iS0) || iS1<iS0+3
    sub = [];
    return
end
idxS = iS0:iS1;
tq = tGrid(idxS);
pInterp = interp1(tKnots.',pKnots.',tq.','pchip').';
aInterp = interp1(tKnots.',aKnots.',tq.','pchip').';
RInterp = zyxRotationBatch(aInterp);
E = so3ExpBatch(noiseRot(:,idxS));
RNoisy = pagemtimes(RInterp,E);
sub = struct('t',tq,'p',pInterp+noiseP(:,idxS),'R',RNoisy);
end

function R = zyxRotationBatch(ang)
% Vectorized right-hand ZYX rotation matrices (3 x 3 x N) from ang (3 x N).
n = size(ang,2);
cr = cos(ang(1,:)); sr = sin(ang(1,:));
cp = cos(ang(2,:)); sp = sin(ang(2,:));
cy = cos(ang(3,:)); sy = sin(ang(3,:));
R = zeros(3,3,n);
R(1,1,:) = cy.*cp;
R(1,2,:) = cy.*sp.*sr-sy.*cr;
R(1,3,:) = cy.*sp.*cr+sy.*sr;
R(2,1,:) = sy.*cp;
R(2,2,:) = sy.*sp.*sr+cy.*cr;
R(2,3,:) = sy.*sp.*cr-cy.*sr;
R(3,1,:) = -sp;
R(3,2,:) = cp.*sr;
R(3,3,:) = cp.*cr;
end

function E = so3ExpBatch(v)
% Vectorized Rodrigues SO(3) exponential map (3 x 3 x N) from v (3 x N).
n = size(v,2);
th2 = sum(v.^2,1);
th = sqrt(th2);
small = th<1e-6;
A = ones(1,n);
B = 0.5*ones(1,n);
A(~small) = sin(th(~small))./th(~small);
B(~small) = (1-cos(th(~small)))./th2(~small);
A(small) = 1-th2(small)/6;
B(small) = 0.5-th2(small)/24;

vx = v(1,:); vy = v(2,:); vz = v(3,:);
E = zeros(3,3,n);
E(1,1,:) = 1-B.*(vy.^2+vz.^2);
E(1,2,:) = -A.*vz+B.*vx.*vy;
E(1,3,:) =  A.*vy+B.*vx.*vz;
E(2,1,:) =  A.*vz+B.*vx.*vy;
E(2,2,:) = 1-B.*(vx.^2+vz.^2);
E(2,3,:) = -A.*vx+B.*vy.*vz;
E(3,1,:) = -A.*vy+B.*vx.*vz;
E(3,2,:) =  A.*vx+B.*vy.*vz;
E(3,3,:) = 1-B.*(vx.^2+vy.^2);
end

function Q = alignVectors(a,b)
v = cross(a,b);
s = norm(v);
if s<1e-12, Q = eye(3); return; end
K = [0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0]/s;
Q = eye(3)+sin(atan2(s,dot(a,b)))*K+(1-dot(a,b))*(K*K);
end
