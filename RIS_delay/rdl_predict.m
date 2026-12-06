function pred = rdl_predict(c,hist,tTarget,method)
%RDL_PREDICT Predict the RIS pose at a future instant from past pose samples.
%   pred = rdl_predict(c,hist,tTarget)          method = c.predict.method
%   pred = rdl_predict(c,hist,tTarget,method)
%   hist.t (1xN, s, increasing)  sample instants (only samples already AVAILABLE)
%   hist.p (3xN, m)               lower-face centre p_b (world)
%   hist.R (3x3xN)                board rotation R (world <- board)
%   tTarget                       instant the LC program is designed for,
%                                 normally t_sample + rdl_latency(c).horizonS
%   Pose components x = [p; v], v = log(R_N^T R_k) the rotation vector
%   relative to the latest sample (body frame), so no wrap-around occurs.
%   Methods:
%     'hold'      x(t+h) = x(t)                         (no prediction)
%     'cv','ca'   least-squares polynomial (deg 1 / 2) over c.predict.polyWindowS
%     'ar'        AR(p) per component on a uniform grid (c.predict.ar*)
%     'vff_ar'    variable-forgetting-factor RLS AR(p) with intercept (fast
%                 transient / rogue-wave tracking without stale-mean drag)
%     'harmonic'  ridge fit of a frequency bank in c.predict.harmonicBandHz
%                 (sea-wave motion is a sum of harmonics) + linear trend
%     'auto'      the candidate of c.predict.autoCandidates with the smallest
%                 recent back-test spot error (angle x leverM + position)
%   pred.R, pred.p, pred.method, pred.horizonS, pred.state (6x1).
if nargin<4 || isempty(method), method = c.predict.method; end
t = hist.t(:).';
N = numel(t);
assert(N>=3,'rdl:History','At least three pose samples are needed.');
h = tTarget-t(N);
X = poseComponents(hist);
if strcmp(method,'auto')
    method = chooseMethod(c,hist,h);
end
x = predictComponents(c.predict,t,X,h,method);
R0 = hist.R(:,:,N);
pred = struct('R',R0*rdl_so3_exp(x(4:6)),'p',x(1:3),'method',method, ...
    'horizonS',h,'state',x);
end

function X = poseComponents(hist)
N = numel(hist.t);
R0 = hist.R(:,:,N);
X = zeros(6,N);
X(1:3,:) = hist.p;
for k = 1:N
    X(4:6,k) = rdl_so3_log(R0.'*hist.R(:,:,k));
end
end

function x = predictComponents(o,t,X,h,method)
N = numel(t);
switch method
    case 'hold'
        x = X(:,N);
    case {'cv','ca'}
        degree = 1+strcmp(method,'ca');
        use = t>=t(N)-o.polyWindowS;
        if nnz(use)<degree+2
            use(max(1,N-degree-1):N) = true;
        end
        tau = (t(use)-t(N)).';
        V = tau.^(0:degree);
        coef = V\X(:,use).';
        x = (h.^(0:degree)*coef).';
    case 'ar'
        x = arPredict(o,t,X,h);
    case 'vff_ar'
        x = vffArPredict(o,t,X,h);
    case 'harmonic'
        x = harmonicPredict(o,t,X,h);
    otherwise
        error('rdl:Method','Unknown prediction method "%s".',method);
end
end

function x = arPredict(o,t,X,h)
dt = o.arStepS;
p = o.arOrder;
span = min(o.arWindowS,t(end)-t(1));
K = floor(span/dt)+1;
tu = t(end)-(K-1:-1:0)*dt;
Y = interp1(t.',X.',tu.','linear','extrap');        % K x 6
x = zeros(6,1);
steps = max(h,0)/dt;
n = ceil(steps);
for j = 1:6
    y = Y(:,j);
    mu = mean(y);
    y = y-mu;
    if K<=2*p || n==0
        x(j) = y(end)+mu;
        continue
    end
    A = zeros(K-p,p);
    for k = 1:p
        A(:,k) = y(p+1-k:K-k);
    end
    b = y(p+1:K);
    G = A.'*A;
    coef = (G+o.ridge*trace(G)/p*eye(p))\(A.'*b);
    past = flipud(y(end-p+1:end));               % newest first
    values = zeros(n+1,1);
    values(1) = y(end);
    for k = 1:n
        next = coef.'*past;
        past = [next;past(1:end-1)];
        values(k+1) = next;
    end
    frac = steps-(n-1);
    x(j) = values(n)+(values(n+1)-values(n))*frac+mu;
end
end

function x = vffArPredict(o,t,X,h)
% Adaptive variable-forgetting-factor ridge AR(p) on a uniform resampled grid.
% Uses a causal two-stage scheme:
%   1. Fit stationary ridge AR(p) over the window and compare recent causal
%      one-step innovation energy (last vffRecentS) against the earlier baseline.
%   2. Map excess innovation ratio smoothly to an exponential forgetting factor
%      lambda in [vffLambdaMin, vffLambdaMax], re-centering with the weighted
%      mean and solving the weighted ridge normal equations in closed form.
% In stationary seas lambda stays near vffLambdaMax (~5 s memory, matching AR);
% during a sudden/rogue wave lambda drops toward vffLambdaMin (~0.22 s memory)
% to shed stale pre-transient mean and dynamics without RLS covariance blowup.
dt = o.arStepS;
p = o.arOrder;
span = min(o.arWindowS,t(end)-t(1));
K = floor(span/dt)+1;
tu = t(end)-(K-1:-1:0)*dt;
Y = interp1(t.',X.',tu.','linear','extrap');        % K x 6
x = zeros(6,1);
steps = max(h,0)/dt;
n = ceil(steps);

lamMax = 0.998;
lamMin = 0.975;
recentS = 0.35;
sens = 2.5;
if isfield(o,'vffLambdaMax'), lamMax = o.vffLambdaMax; end
if isfield(o,'vffLambdaMin'), lamMin = o.vffLambdaMin; end
if isfield(o,'vffRecentS'), recentS = o.vffRecentS; end
if isfield(o,'vffSensitivity'), sens = o.vffSensitivity; end

M = K-p;
nRec = max(p+2,min(round(recentS/dt),floor(0.35*M)));

for j = 1:6
    y = Y(:,j);
    if K<=2*p+2 || n==0
        x(j) = y(end);
        continue
    end
    % Stage 1: causal baseline AR(p) residual monitor
    mu0 = mean(y);
    yc0 = y-mu0;
    A0 = zeros(M,p);
    for kk = 1:p
        A0(:,kk) = yc0(p+1-kk:K-kk);
    end
    b0 = yc0(p+1:K);
    G0 = A0.'*A0;
    coef0 = (G0+o.ridge*max(trace(G0)/p,1e-12)*eye(p))\(A0.'*b0);
    res = b0-A0*coef0;
    resBase = res(1:M-nRec);
    resRec = res(M-nRec+1:M);
    innovRatio = mean(resRec.^2)/max(mean(resBase.^2),1e-12);
    % Also monitor sudden local slope/curvature energy jump vs earlier baseline
    dy = diff(y);
    dRec = dy(max(1,end-nRec+1):end);
    dBase = dy(1:max(1,end-nRec));
    slopeRatio = mean(dRec.^2)/max(mean(dBase.^2),1e-12);
    burstRatio = max(innovRatio,slopeRatio);

    drop = tanh(max(0,burstRatio-1.5)/sens);
    lam = max(lamMin,lamMax-(lamMax-lamMin)*drop);

    % Stage 2: exponentially weighted ridge AR(p) with weighted local mean
    w = lam.^((M-1:-1:0).');
    w = w/sum(w);
    muW = sum(w.*y(p+1:K));
    yw = y-muW;
    Aw = zeros(M,p);
    for kk = 1:p
        Aw(:,kk) = yw(p+1-kk:K-kk);
    end
    bw = yw(p+1:K);
    AwW = Aw.*w;
    Gw = Aw.'*AwW;
    coef = (Gw+o.ridge*max(trace(Gw)/p,1e-12)*eye(p))\(AwW.'*bw);

    % Safeguard only against genuine unstable blowup (keep unit-circle wave poles intact)
    C = diag(ones(p-1,1),-1);
    C(1,:) = coef.';
    rho = max(abs(eig(C)));
    if rho>1.03
        scale = 1.03/rho;
        coef = coef.*(scale.^(1:p).');
    end

    past = flipud(yw(end-p+1:end));
    values = zeros(n+1,1);
    values(1) = yw(end);
    for k = 1:n
        next = coef.'*past;
        past = [next;past(1:end-1)];
        values(k+1) = next;
    end
    frac = steps-(n-1);
    x(j) = values(n)+(values(n+1)-values(n))*frac+muW;
end
end

function x = harmonicPredict(o,t,X,h)
use = t>=t(end)-o.harmonicWindowS;
tau = (t(use)-t(end)).';
f = linspace(o.harmonicBandHz(1),o.harmonicBandHz(2),o.harmonicCount);
basis = @(s) [ones(numel(s),1),s,cos(2*pi*s*f),sin(2*pi*s*f)];
A = basis(tau);
G = A.'*A;
coef = (G+o.ridge*trace(G)/size(A,2)*eye(size(A,2)))\(A.'*X(:,use).');
x = (basis(h)*coef).';
end

function method = chooseMethod(c,hist,h)
% Rank the candidates on the recent history: predict from t_k to t_k + h
% and compare with the (noisy) measured pose at t_k + h.
o = c.predict;
t = hist.t(:).';
N = numel(t);
latest = t(N)-h;
earliest = max(t(1)+max([o.arWindowS,o.polyWindowS,1]),t(N)-o.autoWindowS);
candidates = o.autoCandidates;
if latest<=earliest
    method = candidates{1};
    return
end
tests = linspace(earliest,latest,o.autoTests);
score = zeros(1,numel(candidates));
for k = 1:numel(tests)
    i = find(t<=tests(k),1,'last');
    j = find(t>=t(i)+h,1,'first');
    if isempty(j), continue, end
    sub = struct('t',t(1:i),'p',hist.p(:,1:i),'R',hist.R(:,:,1:i));
    X = poseComponents(sub);
    for m = 1:numel(candidates)
        x = predictComponents(o,sub.t,X,t(j)-t(i),candidates{m});
        Rp = hist.R(:,:,i)*rdl_so3_exp(x(4:6));
        angle = norm(rdl_so3_log(hist.R(:,:,j).'*Rp));
        score(m) = score(m)+(o.leverM*angle+norm(x(1:3)-hist.p(:,j)))^2;
    end
end
[~,best] = min(score);
method = candidates{best};
end
