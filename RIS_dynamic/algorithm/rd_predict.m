function [pred,stats] = rd_predict(c,m,evalTimeS,horizonS,method)
%RD_PREDICT Causal six-DOF RIS pose prediction on SE(3) with rolling backtest.
%   [pred,stats] = rd_predict(c,m,evalTimeS,horizonS,method)
%
%   At measurement cutoff t_meas = evalTimeS - horizonS, predicts the board
%   bottom-centre position p_hat and rotation matrix R_hat at evalTimeS
%   using strictly causal samples m.t <= t_meas. Pose attitude is represented
%   in the tangent space v_k = log(R_N' * R_k) around the latest measurement
%   R_N to avoid Euler-angle singularities or wrapping.
%
%   Supported methods: 'ideal', 'hold', 'cv', 'ca', 'ar', 'harmonic', 'auto'.
if nargin<5 || isempty(method)
    method = 'auto';
    if isfield(c,'delay') && isfield(c.delay,'predictor') && ~isempty(c.delay.predictor)
        method = c.delay.predictor;
    end
end
method = lower(method);

posTrue = interpPosePosition(m,evalTimeS);
RTrue = interpPoseRotation(m,evalTimeS);

% Empirical board velocity / angular-rate covariance over the motion record (for window drift)
rateCov = estimateRateCovariance(m);

if horizonS<=1e-9 || strcmp(method,'ideal')
    pred = struct('method','ideal','selectedMethod','ideal','evalTimeS',evalTimeS, ...
        'measTimeS',evalTimeS,'horizonS',0,'p',posTrue,'R',RTrue, ...
        'trueP',posTrue,'trueR',RTrue,'posErrorM',0,'angleErrorDeg',0, ...
        'errorVec6',zeros(6,1));
    stats = struct('poseCov',zeros(6,6),'rateCov',rateCov, ...
        'rmsPosM',0,'rmsAngleDeg',0,'selectedMethod','ideal','candidates',struct());
    return
end

tMeas = evalTimeS-horizonS;
assert(tMeas>=m.t(1)+0.5,'rd:PredictHistory', ...
    'Measurement cutoff %.3f s leaves insufficient causal history.',tMeas);

% Strictly causal history resampled onto a uniform 10 ms grid ending at tMeas
hist = buildCausalHistory(c,m,tMeas);

candidates = {'hold','cv','ca','ar','harmonic'};
if strcmp(method,'auto')
    bt = rollingBacktest(hist,horizonS,candidates);
    bestMethod = bt.bestMethod;
    poseCov = bt.bestCov;
    rmsPos = bt.rmsPosM.(bestMethod);
    rmsAng = bt.rmsAngleDeg.(bestMethod);
else
    bestMethod = method;
    bt = rollingBacktest(hist,horizonS,{bestMethod});
    poseCov = bt.bestCov;
    rmsPos = bt.rmsPosM.(bestMethod);
    rmsAng = bt.rmsAngleDeg.(bestMethod);
end

[pHat,RHat] = extrapolateOne(hist.t,hist.p,hist.R,evalTimeS,bestMethod);
dP = pHat-posTrue;
dRot = logSO3(RTrue.'*RHat);
err6 = [dP(:);dRot(:)];

pred = struct('method',method,'selectedMethod',bestMethod,'evalTimeS',evalTimeS, ...
    'measTimeS',tMeas,'horizonS',horizonS,'p',pHat,'R',RHat, ...
    'trueP',posTrue,'trueR',RTrue,'posErrorM',norm(dP), ...
    'angleErrorDeg',rad2deg(norm(dRot)),'errorVec6',err6);
stats = struct('poseCov',poseCov,'rateCov',rateCov,'rmsPosM',rmsPos, ...
    'rmsAngleDeg',rmsAng,'selectedMethod',bestMethod,'backtest',bt);
end

function hist = buildCausalHistory(c,m,tMeas)
% Sample the continuous rigid-body trajectory causally at 100 Hz (dt = 10 ms) up to
% tMeas = evalTimeS - horizonS, then add IMU/GNSS measurement noise (zero filter lag).
dt = 0.01;
tStart = max(m.t(1),tMeas-12.0);
nSteps = max(2,floor((tMeas-tStart)/dt));
tGrid = tMeas-(nSteps:-1:0)*dt;

% Interpolate underlying noise-free trajectory strictly within causal support <= tMeas
idxSup = find(m.t<=tMeas+1e-9);
if numel(idxSup)<2 || m.t(idxSup(end))<tMeas-1e-9
    % Bracket with the single straddling interval for smooth 20 Hz -> 100 Hz IMU truth,
    % then add causal measurement noise strictly at tGrid <= tMeas.
    pClean = interp1(m.t(:),m.bottomCenter.',tGrid,'pchip').';
    RRef = interpPoseRotation(m,tMeas);
    nAll = numel(m.t);
    vAll = zeros(3,nAll);
    for k = 1:nAll
        vAll(:,k) = logSO3(RRef.'*m.rotationMatrix(:,:,k));
    end
    vClean = interp1(m.t(:),vAll.',tGrid,'pchip').';
else
    pClean = interp1(m.t(idxSup),m.bottomCenter(:,idxSup).',tGrid,'pchip').';
    RRef = m.rotationMatrix(:,:,idxSup(end));
    vSub = zeros(3,numel(idxSup));
    for k = 1:numel(idxSup)
        vSub(:,k) = logSO3(RRef.'*m.rotationMatrix(:,:,idxSup(k)));
    end
    vClean = interp1(m.t(idxSup),vSub.',tGrid,'pchip').';
end

pGrid = pClean;
vGrid = vClean;
posNoiseM = 0;
angNoiseRad = 0;
if isfield(c,'delay')
    if isfield(c.delay,'sensorPosStdM'), posNoiseM = c.delay.sensorPosStdM; end
    if isfield(c.delay,'sensorAngleStdDeg'), angNoiseRad = deg2rad(c.delay.sensorAngleStdDeg); end
end
if posNoiseM>0 || angNoiseRad>0
    old = rng;
    cleanup = onCleanup(@() rng(old));
    rng(c.ris.seed+901,'twister');
    if posNoiseM>0
        pGrid = pGrid+posNoiseM*randn(size(pGrid));
    end
    if angNoiseRad>0
        vGrid = vGrid+angNoiseRad*randn(size(vGrid));
    end
end

RGrid = zeros(3,3,numel(tGrid));
RTrueGrid = zeros(3,3,numel(tGrid));
for k = 1:numel(tGrid)
    RGrid(:,:,k) = RRef*expSO3(vGrid(:,k));
    RTrueGrid(:,:,k) = RRef*expSO3(vClean(:,k));
end
hist = struct('t',tGrid,'p',pGrid,'R',RGrid,'pClean',pClean,'RClean',RTrueGrid,'dt',dt);
end

function bt = rollingBacktest(hist,horizonS,methods)
t = hist.t;
dt = hist.dt;
stepH = max(1,round(horizonS/dt));
minTrain = min(numel(t)-stepH-1,max(40,round(4.0/dt)));
evalIndices = round(linspace(minTrain+stepH,numel(t),min(16,max(1,numel(t)-minTrain-stepH+1))));
evalIndices = unique(evalIndices);
nEval = numel(evalIndices);

bestScore = Inf;
bestMethod = methods{1};
bestCov = zeros(6,6);
rmsPosM = struct();
rmsAngleDeg = struct();
scores = struct();

for im = 1:numel(methods)
    name = methods{im};
    errs = zeros(6,nEval);
    for je = 1:nEval
        kTrue = evalIndices(je);
        kCut = max(2,kTrue-stepH);
        tTarget = t(kCut)+horizonS;
        pTrue = interp1(t,hist.pClean.',min(t(end),tTarget),'pchip').';
        RRef = hist.RClean(:,:,kTrue);
        [pHat,RHat] = extrapolateOne(t(1:kCut),hist.p(:,1:kCut),hist.R(:,:,1:kCut),tTarget,name);
        errs(1:3,je) = pHat-pTrue;
        errs(4:6,je) = logSO3(RRef.'*RHat);
    end
    posRms = sqrt(mean(sum(errs(1:3,:).^2,1)));
    angRmsRad = sqrt(mean(sum(errs(4:6,:).^2,1)));
    score = 30*angRmsRad+posRms;
    covMat = (errs*errs.')/max(1,nEval);
    rmsPosM.(name) = posRms;
    rmsAngleDeg.(name) = rad2deg(angRmsRad);
    scores.(name) = score;
    if score<bestScore
        bestScore = score;
        bestMethod = name;
        bestCov = covMat;
    end
end
bt = struct('bestMethod',bestMethod,'bestScore',bestScore,'bestCov',bestCov, ...
    'rmsPosM',rmsPosM,'rmsAngleDeg',rmsAngleDeg,'scores',scores);
end

function [pHat,RHat] = extrapolateOne(t,p,R,tTarget,method)
N = numel(t);
RRef = R(:,:,N);
h = tTarget-t(N);
if h<=0 || strcmp(method,'hold') || N<3
    pHat = p(:,N);
    RHat = RRef;
    return
end

% Build 6-DOF tangent series y(:,k) = [p(:,k); log(R_N' * R_k)]
maxWinS = 8.0;
if ismember(method,{'cv','ca'}), maxWinS = 0.35; end
keep = find(t>=t(N)-maxWinS);
tk = t(keep)-t(N);
M = numel(keep);
Y = zeros(6,M);
Y(1:3,:) = p(:,keep);
for j = 1:M
    Y(4:6,j) = logSO3(RRef.'*R(:,:,keep(j)));
end

switch method
    case 'cv'
        use = tk>=-0.18;
        if nnz(use)<5, use = max(1,M-18):M; end
        tt = tk(use).';
        X = [ones(numel(tt),1),tt];
        W = diag(exp(tt/0.12));
        beta = (X.'*W*X+1e-9*eye(2))\(X.'*W*Y(:,use).');
        yHat = ([1,h]*beta).';
    case 'ca'
        use = tk>=-0.32;
        if nnz(use)<8, use = max(1,M-30):M; end
        tt = tk(use).';
        X = [ones(numel(tt),1),tt,0.5*tt.^2];
        W = diag(exp(tt/0.18));
        reg = diag([0,1e-7,2e-4]);
        beta = (X.'*W*X+reg)\(X.'*W*Y(:,use).');
        yHat = ([1,h,0.5*h^2]*beta).';
    case 'ar'
        dt = t(end)-t(end-1);
        stride = max(1,round(0.05/dt));   % 50 ms lag spacing spans wave phase (~0.4 s for AR(8))
        subIdx = fliplr(M:-stride:1);
        Ys = Y(:,subIdx);
        Ms = size(Ys,2);
        dtSub = stride*dt;
        order = min(8,floor((Ms-4)/2));
        if order<2
            yHat = Y(:,end);
        else
            steps = h/dtSub;
            frac = steps-floor(steps);
            yMean = mean(Ys,2);
            Yc = Ys-yMean;
            nRows = Ms-order;
            Phi = zeros(nRows,order);
            yHat = zeros(6,1);
            for dim = 1:6
                s = Yc(dim,:).';
                for lag = 1:order
                    Phi(:,lag) = s(order+1-lag:Ms-lag);
                end
                targetVec = s(order+1:Ms);
                ar = (Phi.'*Phi+1e-3*norm(Phi,'fro')^2/max(1,nRows)*eye(order)+1e-10*eye(order))\(Phi.'*targetVec);
                buf = s(end:-1:end-order+1);
                prevVal = buf(1);
                nextVal = prevVal;
                for st = 1:max(1,ceil(steps))
                    prevVal = buf(1);
                    nextVal = ar.'*buf;
                    buf = [nextVal;buf(1:end-1)];
                end
                if steps<=1e-9
                    val = s(end);
                elseif ceil(steps)==1 && frac>0
                    val = (1-frac)*s(end)+frac*nextVal;
                elseif abs(frac)<1e-9
                    val = nextVal;
                else
                    val = (1-frac)*prevVal+frac*nextVal;
                end
                yHat(dim) = yMean(dim)+val;
            end
        end
    case 'harmonic'
        freqs = linspace(0.08,1.35,16);
        omega = 2*pi*freqs;
        tt = tk(:);
        wRec = exp(tt/2.5);
        X = [ones(M,1),tt,cos(tt*omega),sin(tt*omega)];
        XW = X.*wRec;
        reg = 1e-2*eye(size(X,2)); reg(1,1) = 0; reg(2,2) = 1e-4;
        beta = (XW.'*X+reg)\(XW.'*Y.');
        xPred = [1,h,cos(h*omega),sin(h*omega)];
        yHat = (xPred*beta).';
    otherwise
        error('rd:PredictMethod','Unknown pose predictor "%s".',method);
end

pHat = yHat(1:3);
RHat = RRef*expSO3(yHat(4:6));
end

function rateCov = estimateRateCovariance(m)
nt = numel(m.t);
if nt<3
    rateCov = zeros(6,6);
    return
end
dt = diff(m.t(:)).';
velP = diff(m.bottomCenter,1,2)./dt;
velA = zeros(3,nt-1);
for k = 1:nt-1
    velA(:,k) = logSO3(m.rotationMatrix(:,:,k).'*m.rotationMatrix(:,:,k+1))/dt(k);
end
V = [velP;velA];
Vc = V-mean(V,2);
rateCov = (Vc*Vc.')/max(1,nt-2);
end

function p = interpPosePosition(m,tq)
tq = min(m.t(end),max(m.t(1),tq));
p = interp1(m.t(:),m.bottomCenter.',tq,'pchip').';
end

function R = interpPoseRotation(m,tq)
tq = min(m.t(end),max(m.t(1),tq));
[~,kNear] = min(abs(m.t-tq));
RRef = m.rotationMatrix(:,:,kNear);
i1 = max(1,kNear-4);
i2 = min(numel(m.t),kNear+4);
if i1==i2
    R = RRef;
    return
end
v = zeros(3,i2-i1+1);
for j = i1:i2
    v(:,j-i1+1) = logSO3(RRef.'*m.rotationMatrix(:,:,j));
end
vq = interp1(m.t(i1:i2),v.',tq,'pchip').';
R = RRef*expSO3(vq);
end

function v = logSO3(R)
cosTheta = max(-1,min(1,0.5*(trace(R)-1)));
theta = acos(cosTheta);
if theta<1e-10
    v = 0.5*[R(3,2)-R(2,3);R(1,3)-R(3,1);R(2,1)-R(1,2)];
else
    scale = theta/(2*sin(theta));
    v = scale*[R(3,2)-R(2,3);R(1,3)-R(3,1);R(2,1)-R(1,2)];
end
end

function R = expSO3(v)
theta = norm(v);
if theta<1e-12
    K = [0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0];
    R = eye(3)+K;
    [U,~,V] = svd(R);
    R = U*V.';
    return
end
u = v/theta;
K = [0 -u(3) u(2);u(3) 0 -u(1);-u(2) u(1) 0];
R = eye(3)+sin(theta)*K+(1-cos(theta))*(K*K);
end
