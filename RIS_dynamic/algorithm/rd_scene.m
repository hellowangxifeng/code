function s = rd_scene(c,wind)
%RD_SCENE Frozen optical arrival instant + causal latency-predicted design pose.
%   s = rd_scene(c,wind)
%   1. Directional Neumann sea (sea_wave) drives 6-DOF board motion (rd_motion).
%      At arrival instant t* = c.sea.freezeTimeS the true board pose is
%      (R_true, p_true) and the rough sea surface is eta(x,y,t*).
%   2. Causal pose prediction via RIS_delay (rd_delay): from samples m.t <= t* - h
%      predicts (R_hat, p_hat) for phase synthesis (gDesign) and estimates
%      out-of-sample residual covariance poseCov and window drift rateCov.
%   3. 99.9% incident-spot tile selection (rd_active_tiles): retains only the
%      ~230 illuminated tiles instead of all 1600 tiles, cutting reachable-cone
%      and phase-synthesis cost by ~5x.
%   4. True-pose optics: lower-face MC (rp_mc), tile illumination (rp_illuminate),
%      independent validation MC (wris_mc), and rough-surface direct MC (rd_direct_mc).
g0 = calmGeometry(c);
m = rd_motion(c,wind,c.ris.seed);
[~,k] = min(abs(m.t-c.sea.freezeTimeS));
tEval = m.t(k);
pTrue = m.bottomCenter(:,k);
RTrue = m.rotationMatrix(:,:,k);

latency = rd_delay('latency',c);
[pred,predStats] = rd_delay('predict',c,m,tEval,c.delay.profile,c.delay.predictor);
pHat = pred.p;
RHat = pred.R;

pTx = g0.pTx;
dTx = g0.dTx;
RTx = g0.RTx;
if c.tx.trackBoard
    % TX pointing tracks the predicted board centre at arrival time
    dTx = (pHat-pTx)/norm(pHat-pTx);
    RTx = alignment(g0.dTx,dTx)*g0.RTx;
end
Zc = g0.pRis(3)+g0.hIn;
probeZ = Zc+max(c.scene.distancesM);
tx = struct('position',pTx,'direction',dTx,'rotation',RTx);

motionTrue = struct('t',tEval,'rotationMatrix',RTrue,'bottomCenter',pTrue);
rxProbe = struct('position',[pTrue(1:2);probeZ],'nominal',[pTrue(1:2);probeZ]);
g = rp_geometry(c,motionTrue,tx,rxProbe,1);

motionDesign = struct('t',tEval,'rotationMatrix',RHat,'bottomCenter',pHat);
rxProbeDesign = struct('position',[pHat(1:2);probeZ],'nominal',[pHat(1:2);probeZ]);
gDesign = rp_geometry(c,motionDesign,tx,rxProbeDesign,1);

fprintf(['[scene] U = %g m/s, t* = %.2f s: tilt %.2f deg, heave %+.3f m, ' ...
    'latency %s (h = %.1f ms, %s -> err %.2f cm / %.3f deg)\n'], ...
    wind,tEval,acosd(min(1,RTrue(3,3))),pTrue(3)-g0.pRis(3), ...
    latency.profile,latency.horizonMs,pred.selectedMethod,100*pred.posErrorM,pred.angleErrorDeg);

mc = rp_mc(c,g);
a = rp_illuminate(c,g,mc);
trueBase = rd_active_tiles(c,g,a);
if latency.horizonS<=1e-9 || strcmp(pred.selectedMethod,'ideal')
    designBase = trueBase;
else
    designBase = rd_active_tiles(c,gDesign);
end
fprintf('  99.9%% spot-covered tiles: %d / %d (%.2f%% ballistic power)\n', ...
    designBase.tileCount,designBase.totalTiles,100*designBase.coverageFraction);

if strcmp(c.rx.placement,'frozen')
    placement = gDesign;
    [q0,cone] = rd_rx_direction(c,designBase);
else
    placement = g0;
    [q0,cone] = rd_rx_direction(c,rd_active_tiles(c,g0));
end

fprintf('  RIS validation MC: %d packets\n',round(c.validation.photons));
[~,packets] = wris_mc(rd_transport(c,c.validation.photons),g,c.mc.seed+c.validation.seedOffset);
lcp = rd_ris_packets(c,g,packets);
clear packets

crossing = pTx(1:2)-pTx(3)/dTx(3)*dTx(1:2);
sea = rd_surface(m,tEval,c.surface,crossing);
fprintf('  no-RIS rough-surface MC: %d packets\n',round(c.direct.photons));
air = rd_direct_mc(rd_transport(c,c.direct.photons),g,sea,c.mc.seed+c.direct.seedOffset);
[eta,slope] = RIS_wave_field(m,crossing.',tEval);
if abs(air.energyResidual)>1e-9
    warning('rd:Energy','Direct MC energy ledger residual %.3g at U = %g m/s.',air.energyResidual,wind);
end

pose = struct('timeS',tEval,'tiltDeg',acosd(min(1,RTrue(3,3))),'heaveM',pTrue(3)-g0.pRis(3), ...
    'offsetXYM',(pTrue(1:2)-g0.pRis(1:2)).','normal',RTrue(:,3).', ...
    'incidenceOnBoardDeg',g.incidenceDeg,'txRepointDeg',acosd(min(1,dot(dTx,g0.dTx))), ...
    'surfaceEtaM',eta,'surfaceSlopeDeg',atand(norm(slope)), ...
    'significantWaveHeightM',4*sqrt(sum(abs(m.wave.coefficient).^2)/2), ...
    'maxTiltRecordDeg',m.validity.maxTiltDeg,'boardInputPowerW',a.activePowerW, ...
    'boardBallisticPowerW',a.activeDirectPowerW, ...
    'coveredTiles',designBase.tileCount,'coverageFraction',designBase.coverageFraction, ...
    'latencyProfile',latency.profile,'horizonMs',latency.horizonMs, ...
    'predictor',pred.selectedMethod,'predPosErrorM',pred.posErrorM, ...
    'predAngleErrorDeg',pred.angleErrorDeg,'covSamples',predStats.covSamples);
ledger = rmfield(air,{'pos','dir','power','ballistic'});
s = struct('wind',wind,'g',g,'gDesign',gDesign,'g0',g0,'Zc',Zc,'q0',q0,'cone',cone, ...
    'placement',placement,'mc',mc,'a',a,'trueBase',trueBase,'designBase',designBase, ...
    'latency',latency,'prediction',pred,'predStats',predStats, ...
    'lcp',lcp,'air',air,'pose',pose,'directLedger',ledger,'crossingXY',crossing.');
end

function g = calmGeometry(c)
g = wris_reference(c);
g.sourceLocal = g.RRis.'*(g.pTx-g.pRis);
g.directionLocal = g.RRis.'*g.dTx;
g.hIn = c.ris.thickness*c.optics.screenFraction;
g.hOut = c.ris.thickness-g.hIn;
g.zTop = c.ris.thickness;
g.rxPlaneZ = g.pRis(3)+g.hIn+max(c.scene.distancesM);
g.rxDesired = [g.pRis(1:2);g.rxPlaneZ];
g.time = 0;
g.incidenceDeg = acosd(g.directionLocal(3));
end

function Q = alignment(a,b)
v = cross(a,b);
s = norm(v);
if s<1e-12, Q = eye(3); return; end
K = [0 -v(3) v(2); v(3) 0 -v(1); -v(2) v(1) 0]/s;
Q = eye(3)+sin(atan2(s,dot(a,b)))*K+(1-dot(a,b))*(K*K);
end
