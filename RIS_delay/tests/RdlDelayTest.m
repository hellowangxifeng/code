function tests = RdlDelayTest
%RDLDELAYTEST Quick checks of RIS_delay. Run: r = runtests('tests/RdlDelayTest.m'); table(r)
tests = functiontests(localfunctions);
end

function setupOnce(t)
addpath(fileparts(fileparts(mfilename('fullpath'))));
t.TestData.c = rdl_config();
end

function testRotationRoundTrip(t)
v = [0.3;-0.2;1.1];
verifyLessThan(t,norm(rdl_so3_log(rdl_so3_exp(v))-v),1e-12);
R = rdl_so3_exp([0;pi-1e-9;0]);
verifyLessThan(t,norm(rdl_so3_exp(rdl_so3_log(R))-R,'fro'),1e-6);
end

function testLatencyHorizon(t)
c = t.TestData.c;
L = rdl_latency(c);
tau = 35/log(9);
expected = 7.5+3+3+tau*log(2)+35/2;
verifyEqual(t,L(2).horizonMs,expected,'AbsTol',1e-9);
verifyTrue(t,L(1).horizonMs<L(2).horizonMs && L(2).horizonMs<L(3).horizonMs);
r = rdl_lc_response('first_order',20);
verifyEqual(t,r.fraction(r.t90Ms)-r.fraction(r.t90Ms-20),0.8,'AbsTol',1e-12);
end

function testConstantVelocityIsExact(t)
c = t.TestData.c;
hist = motionHistory(@(s) [0.1*s;-0.2*s;0.05*s],@(s) [0.02*s;0*s;0.01*s]);
pred = rdl_predict(c,hist,hist.t(end)+0.05,'cv');
truth = rdl_so3_exp([0.02;0;0.01]*(hist.t(end)+0.05));
verifyLessThan(t,norm(pred.p-[0.1;-0.2;0.05]*(hist.t(end)+0.05)),1e-9);
verifyLessThan(t,norm(rdl_so3_log(truth.'*pred.R)),1e-9);
end

function testSinusoidPredictors(t)
% One sea harmonic: AR(8) and the harmonic bank must beat 'hold' by far.
c = t.TestData.c;
w = 2*pi/6;
hist = motionHistory(@(s) [0.5*sin(w*s);0.3*cos(w*s);0.4*sin(w*s+1)], ...
    @(s) [0.07*sin(w*s);0.05*cos(w*s+0.3);0*s]);
tT = hist.t(end)+0.06;
truthP = [0.5*sin(w*tT);0.3*cos(w*tT);0.4*sin(w*tT+1)];
errHold = positionError(c,hist,tT,'hold',truthP);
verifyLessThan(t,positionError(c,hist,tT,'ar',truthP),0.05*errHold);
verifyLessThan(t,positionError(c,hist,tT,'ca',truthP),0.05*errHold);
c.predict.harmonicBandHz = [1/6 1/6]; c.predict.harmonicCount = 1;
verifyLessThan(t,positionError(c,hist,tT,'harmonic',truthP),1e-3*errHold);
end

function e = positionError(c,hist,tT,method,truthP)
pred = rdl_predict(c,hist,tT,method);
e = norm(pred.p-truthP);
end

function testJacobianTranslation(t)
% A horizontal shift of the board shifts the spot by the same amount;
% a vertical shift moves it along the exit ray.
c = t.TestData.c;
[J,~,info] = rdl_jacobian(c,eye(3),zeros(3,1),30);
verifyEqual(t,J(:,1:2),eye(2),'AbsTol',1e-6);
q = c.geometry.exitQ(:);
d = [q;sqrt(1-sum(q.^2))];
verifyEqual(t,J(:,3),-d(1:2)/d(3),'AbsTol',1e-6);
verifyEqual(t,numel(info.gradient),2);
s = rdl_effective_jitter(c,J,zeros(6),zeros(6),0.035);
verifyEqual(t,s.sigmaIsoM,c.geometry.positionSigmaM,'AbsTol',1e-12);
end

function testBacktestRuns(t)
c = t.TestData.c;
c.motion.useSynthetic = true; c.motion.duration = 20;
c.backtest.startS = 8; c.backtest.strideS = 2;
m = rdl_synthetic_motion(c,9);
bt = rdl_backtest(c,m,[0.02 0.06],{'hold','cv','ar','vff_ar'});
verifySize(t,bt.rmsAngleDeg,[4 2]);
verifyTrue(t,all(bt.rmsAngleDeg(2:4,2)<bt.rmsAngleDeg(1,2)));
end

function testVffArTracksStationaryAndRogueWave(t)
% 1) Stationary harmonic: vff_ar must beat hold by a wide margin.
c = t.TestData.c;
w = 2*pi/5;
histCalm = motionHistory(@(s) [0.4*sin(w*s);0.25*cos(w*s);0.3*sin(w*s+0.7)], ...
    @(s) [0.06*sin(w*s);0.04*cos(w*s+0.2);0*s]);
tT = histCalm.t(end)+0.06;
truthP = [0.4*sin(w*tT);0.25*cos(w*tT);0.3*sin(w*tT+0.7)];
verifyLessThan(t,positionError(c,histCalm,tT,'vff_ar',truthP), ...
    0.05*positionError(c,histCalm,tT,'hold',truthP));

% 2) Sudden rogue-wave group (steep high-frequency wave packet + mean heave/tilt
%    offset after calm swell, with realistic IMU/GNSS noise): over the burst
%    flank, vff_ar must shed the stale calm regime and beat both hold and batch AR(8).
rng(42);
t0 = 11.8;
sig = 0.55;
wFast = 2*pi*0.95;
rogueP = @(s) [0.05*sin(w*s); 0.03*cos(w*s); ...
    0.05*sin(w*s)+0.40*exp(-0.5*((s-t0)/sig).^2).*(1+0.6*cos(wFast*(s-t0)))];
rogueV = @(s) [0.01*sin(w*s)+0.14*exp(-0.5*((s-t0)/sig).^2).*(1+0.6*cos(wFast*(s-t0))); ...
    0.01*cos(w*s); 0*s];
histFull = motionHistory(rogueP,rogueV);
cNoisy = c;
cNoisy.predict.ridge = 1e-3;
histFull.p = histFull.p+0.002*randn(size(histFull.p));
for k = 1:numel(histFull.t)
    histFull.R(:,:,k) = histFull.R(:,:,k)*rdl_so3_exp(deg2rad(0.03)*randn(3,1));
end
evalTimes = 11.4:0.1:12.0;
errHoldA = zeros(size(evalTimes));
errArA   = zeros(size(evalTimes));
errVffA  = zeros(size(evalTimes));
errHoldP = zeros(size(evalTimes));
errVffP  = zeros(size(evalTimes));
for m = 1:numel(evalTimes)
    tCut = evalTimes(m);
    iCut = find(histFull.t<=tCut+1e-12,1,'last');
    sub = struct('t',histFull.t(1:iCut),'p',histFull.p(:,1:iCut),'R',histFull.R(:,:,1:iCut));
    tTarget = tCut+0.06;
    pTruth = rogueP(tTarget);
    RTruth = rdl_so3_exp(rogueV(tTarget));
    prHold = rdl_predict(cNoisy,sub,tTarget,'hold');
    prAr   = rdl_predict(cNoisy,sub,tTarget,'ar');
    prVff  = rdl_predict(cNoisy,sub,tTarget,'vff_ar');
    errHoldP(m) = norm(prHold.p-pTruth);
    errVffP(m)  = norm(prVff.p-pTruth);
    errHoldA(m) = norm(rdl_so3_log(RTruth.'*prHold.R));
    errArA(m)   = norm(rdl_so3_log(RTruth.'*prAr.R));
    errVffA(m)  = norm(rdl_so3_log(RTruth.'*prVff.R));
end
verifyLessThan(t,rms(errVffP),0.4*rms(errHoldP));
verifyLessThan(t,rms(errVffA),0.4*rms(errHoldA));
verifyLessThan(t,rms(errVffA),rms(errArA));
end

function testInnovationSafetyValve(t)
c = t.TestData.c;
[J,~,~] = rdl_jacobian(c,eye(3),zeros(3,1),30);
poseCov = diag([1e-4 1e-4 1e-4 deg2rad(0.1)^2 deg2rad(0.1)^2 deg2rad(0.05)^2]);
rateCov = zeros(6,6);

% Below gateRatio (1.0x baseline): valve stays OFF and output equals baseline
sBase = rdl_effective_jitter(c,J,poseCov,rateCov,0.035);
sQuiet = rdl_effective_jitter(c,J,poseCov,rateCov,0.035,poseCov);
verifyFalse(t,sQuiet.valve.active);
verifyEqual(t,sQuiet.cov,sBase.cov,'AbsTol',1e-15);

% Sudden transient burst (9x baseline covariance): valve engages and stays PSD
sBurst = rdl_effective_jitter(c,J,poseCov,rateCov,0.035,9*poseCov);
verifyTrue(t,sBurst.valve.active);
verifyGreaterThan(t,sBurst.sigmaIsoM,sBase.sigmaIsoM);
verifyGreaterThan(t,sBurst.valve.inflationFactor,1.0);
verifyGreaterThanOrEqual(t,min(eig(sBurst.cov)),0);
end

function hist = motionHistory(pFun,vFun)
s = 0:1/200:12;
hist = struct('t',s,'p',pFun(s),'R',zeros(3,3,numel(s)));
v = vFun(s);
for k = 1:numel(s)
    hist.R(:,:,k) = rdl_so3_exp(v(:,k));
end
end
