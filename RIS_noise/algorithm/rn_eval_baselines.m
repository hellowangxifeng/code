function evalOut = rn_eval_baselines(c,cache)
%RN_EVAL_BASELINES 7-curve pure-AWGN comparison:
%   4 user schemes from RIS_dynamic (verbatim from ris_dynamic.mat):
%     1. Proposed: Robust ABER/OP
%     2. Ours: Flat top
%     3. Ours: Steering-only
%     4. Ours: Max mean power
%   3 published external baselines:
%     5. Baseline 1: Ishida et al., IEEE PJ 2025 (from-scratch algorithm -> physical plant)
%     6. Baseline 2: Salam et al., OJCOMS 2023   (from-scratch algorithm -> physical plant)
%     7. No-RIS Direct: Nennouche et al., IEEE PJ 2026 (verbatim rough-sea direct link)
%
%   STRICT NO-REUSE GUARANTEE:
%     External baselines 1 & 2 compute their LC tile commands strictly from their
%     own papers' algorithms (rn_baseline_ishida2025, rn_baseline_salam2023) with
%     ZERO reuse of RIS_dynamic candidate maps, causal SO(3) prediction, 1 cm glass
%     Fermat inverse, 99.9% active tile truncation, or Weibull/OT/Brent optimization.
%     They are then propagated through the EXACT SAME physical sea-arrival world
%     (gTrue, cached underwater MC, physical LC board, Fresnel/CZT diffraction, and
%     rp_aperture_channel at the true physical receiver q.targetXY).
P = c.metrics.powerDBm;
Pw = 10.^(P/10)/1000;
np = numel(P);
T = c.metrics.turbulence;
turbRows = c.eval.turbulenceRows;
nt = numel(turbRows);

samples = rp_link_samples(c);
if ~isfolder(c.rnCacheFolder), mkdir(c.rnCacheFolder); end

% Read-only handle to RIS_dynamic cache so rp_mc hits existing mc_*.mat instantly
cDyn = c;
cDyn.cache.folder = c.dynamicCacheFolder;
cDyn.cache.enabled = true;

g0 = calmGeometry(c);
[nz,nw] = size(cache.conds);
results = cell(nz,nw);
summaryRows = {};

for iw = 1:nw
    m = cache.motions{iw};
    [~,kFreeze] = min(abs(m.t - c.sea.freezeTimeS));
    tEval = m.t(kFreeze);
    pTrue = m.bottomCenter(:,kFreeze);
    RTrue = m.rotationMatrix(:,:,kFreeze);

    % Causal auto pose ONLY to match TX pointing on the shared cached underwater beam mc
    [predAuto, ~] = rd_delay('predict',c,m,tEval,c.delay.profile,c.delay.predictor);
    % Zero-order hold (no wave prediction) pose for external baselines
    [predHold, holdStats] = rd_delay('predict',c,m,tEval,c.delay.profile,'hold');

    tx = buildTx(c,g0,predAuto.p);
    probeZ = g0.pRis(3) + g0.hIn + max(c.scene.distancesM);

    gTrue = rp_geometry(c, struct('t',tEval,'rotationMatrix',RTrue,'bottomCenter',pTrue), tx, ...
        struct('position',[pTrue(1:2);probeZ],'nominal',[pTrue(1:2);probeZ]), 1);
    gHold = rp_geometry(c, struct('t',tEval,'rotationMatrix',predHold.R,'bottomCenter',predHold.p), tx, ...
        struct('position',[predHold.p(1:2);probeZ],'nominal',[predHold.p(1:2);probeZ]), 1);

    % Hit RIS_dynamic cached underwater MC & illuminate true board arrival pose
    mc = rp_mc(cDyn, gTrue);
    aTrue = rp_illuminate(cDyn, gTrue, mc);
    trueBase = rd_active_tiles(cDyn, gTrue, aTrue);

    allIds = (1:prod(c.array.count)).';
    allCenters = aTrue.unitCenters;

    for iz = 1:nz
        q = cache.conds{iz,iw};
        rdynCond = cache.Rdyn.cond(iz,iw);
        Z = q.Z;
        target = q.targetXY;
        psi = double(q.psi);
        inFov = psi <= c.study.fovHalfAngleRad;

        gTrueZ = gTrue; gTrueZ.rxPlaneZ = Z; gTrueZ.rxDesired = [target(:); Z];
        gHoldZ = gHold; gHoldZ.rxPlaneZ = Z; gHoldZ.rxDesired = [target(:); Z];

        % ---- Baseline 1: Ishida et al., IEEE Photonics Journal 2025 ----
        extIshida = evalOrLoadExternal(c, 'ishida2025', q.wind, q.distanceM, ...
            @() runExternalOptical(c, gTrueZ, aTrue, mc, trueBase, q, samples, ...
                @() rn_baseline_ishida2025(c, gHoldZ, allIds, allCenters, target, Z, holdStats.rmsAngleDeg)));

        % ---- Baseline 2: Salam et al., IEEE OJCOMS 2023 ----
        extSalam = evalOrLoadExternal(c, 'salam2023', q.wind, q.distanceM, ...
            @() runExternalOptical(c, gTrueZ, aTrue, mc, trueBase, q, samples, ...
                @() rn_baseline_salam2023(c, gHoldZ, allIds, allCenters, target, Z)));

        fprintf(['  [U=%g, z=%g m] External optical propagation ready: ' ...
            'B1(Ishida25) R_eq=%.1f cm, off=%.1f cm | B2(Salam23) R_eq=%.1f cm, off=%.1f cm\n'], ...
            q.wind, q.distanceM, ...
            100*extIshida.spot.equivalentRadiusM, 100*extIshida.offsetM, ...
            100*extSalam.spot.equivalentRadiusM, 100*extSalam.offsetM);

        % Spot radii & offsets for all 7 schemes (using RIS_dynamic maps for schemes 1..4)
        % RIS_dynamic rdynCond.maps order: 1=direct, 2=steering, 3=flat_top, 4=robust_aber, 5=robust_op, 6=max_power
        % RIS_dynamic rdynCond.curves{t} order: 1=direct, 2=steering, 3=flat_top, 4=robust, 5=max_power
        spotEqCm = nan(1,7);
        offsetCm = nan(1,7);
        meanGains = nan(1,7);
        mapOrderDyn = [4, 3, 2, 6]; % robust_aber, flat_top, steering, max_power
        for j = 1:4
            mp = rdynCond.maps(mapOrderDyn(j));
            ev = eig(0.5*(mp.spotCovariance + mp.spotCovariance.'));
            spotEqCm(j) = 100 * 2 * sqrt(mean(max(ev,0))); % matches rp_spot_stats.equivalentRadiusM
            offsetCm(j) = 100 * norm(mp.spotCenter - target);
            meanGains(j) = mp.meanGainField;
        end
        spotEqCm(5) = 100 * extIshida.spot.equivalentRadiusM;
        offsetCm(5) = 100 * extIshida.offsetM;
        meanGains(5) = mean(double(extIshida.gainField(inFov)));

        spotEqCm(6) = 100 * extSalam.spot.equivalentRadiusM;
        offsetCm(6) = 100 * extSalam.offsetM;
        meanGains(6) = mean(double(extSalam.gainField(inFov)));

        meanGains(7) = rdynCond.maps(1).meanGainField;

        % Store compact 2D irradiance maps for Figure 2 (Proposed, Ishida25, Salam23)
        mpProp = rdynCond.maps(4);
        spotMaps = struct( ...
            'proposed', struct('x',mpProp.x,'y',mpProp.y,'field',mpProp.field, ...
                'centerXY',mpProp.spotCenter,'eqRadiusM',spotEqCm(1)/100,'offsetM',offsetCm(1)/100), ...
            'ishida2025', struct('x',extIshida.x,'y',extIshida.y,'field',extIshida.mapField, ...
                'centerXY',extIshida.spot.centerXY,'eqRadiusM',extIshida.spot.equivalentRadiusM, ...
                'offsetM',extIshida.offsetM,'meta',extIshida.meta), ...
            'salam2023', struct('x',extSalam.x,'y',extSalam.y,'field',extSalam.mapField, ...
                'centerXY',extSalam.spot.centerXY,'eqRadiusM',extSalam.spot.equivalentRadiusM, ...
                'offsetM',extSalam.offsetM,'meta',extSalam.meta));

        condEntry = struct('wind',q.wind,'distanceM',q.distanceM,'Z',Z, ...
            'targetXY',target,'fovOutageExact',q.fovOutageExact, ...
            'sigmaBaseCm',100*c.study.positionSigmaM, ...
            'sigmaEffAutoCm',100*q.jitter.sigmaIsoM, ...
            'holdRmsAngleDeg',holdStats.rmsAngleDeg, ...
            'pose',q.pose,'spotMaps',spotMaps, ...
            'spotEqRadiusCm',spotEqCm,'spotOffsetCm',offsetCm, ...
            'meanGainAtDesign',meanGains, ...
            'turbulence',cell(1,nt));

        for it = 1:nt
            tId = turbRows(it);
            ocean = T{tId,1};
            atmo  = T{tId,2};

            % Verbatim 5 curves from RIS_dynamic (order: 1=direct, 2=steer, 3=flat, 4=robust, 5=maxP)
            cvDyn = rdynCond.curves{tId};
            % Pure-AWGN EGG x GG metrics for external baselines via rd_link_metrics verbatim
            mIsh = rd_link_metrics(c, extIshida.gainField, psi, Pw, ocean, atmo);
            mSal = rd_link_metrics(c, extSalam.gainField,  psi, Pw, ocean, atmo);

            % Unified 7-curve order:
            %   1=Proposed(Robust), 2=Flat top, 3=Steering-only, 4=Max mean power,
            %   5=B1:Ishida2025, 6=B2:Salam2023, 7=No-RIS Direct(Nennouche2026)
            aber7 = zeros(7,np); op7 = zeros(7,np); mp7 = zeros(7,np);
            dynMap = [4, 3, 2, 5]; % rows of cvDyn corresponding to our 4 schemes
            for j = 1:4
                aber7(j,:) = cvDyn.aber(dynMap(j),:);
                op7(j,:)   = cvDyn.op(dynMap(j),:);
                mp7(j,:)   = cvDyn.meanPowerW(dynMap(j),:);
            end
            aber7(5,:) = mIsh.aber;       op7(5,:) = mIsh.op;       mp7(5,:) = mIsh.meanPowerW;
            aber7(6,:) = mSal.aber;       op7(6,:) = mSal.op;       mp7(6,:) = mSal.meanPowerW;
            aber7(7,:) = cvDyn.aber(1,:); op7(7,:) = cvDyn.op(1,:); mp7(7,:) = cvDyn.meanPowerW(1,:);

            reqABER = zeros(1,7); reqOP = zeros(1,7);
            for s = 1:7
                reqABER(s) = crossingDBm(P, aber7(s,:), c.rank.targets(1));
                reqOP(s)   = crossingDBm(P, op7(s,:),   c.rank.targets(2));
            end

            condEntry.turbulence{it} = struct('turbulenceId',tId,'ocean',ocean,'atmosphere',atmo, ...
                'aber',aber7,'op',op7,'meanPowerW',mp7, ...
                'requiredABER_dBm',reqABER,'requiredOP_dBm',reqOP);

            for s = 1:7
                summaryRows{end+1} = table(q.wind, q.distanceM, string(ocean), string(atmo), ...
                    s, string(c.schemes.group{s}), string(c.schemes.keys{s}), string(c.schemes.labels{s}), ...
                    meanGains(s), spotEqCm(s), offsetCm(s), reqABER(s), reqOP(s), ...
                    reqABER(s)-reqABER(1), reqOP(s)-reqOP(1), ...
                    'VariableNames',{'windMps','distanceM','ocean','atmosphere', ...
                    'schemeId','group','schemeKey','schemeLabel', ...
                    'meanGainAtDesign','spotEqRadiusCm','spotOffsetCm', ...
                    'reqPowerABER_dBm','reqPowerOP_dBm', ...
                    'gapVsProposedABER_dB','gapVsProposedOP_dB'}); %#ok<AGROW>
            end
        end
        results{iz,iw} = condEntry;
    end
end

evalOut = struct('powerDBm',P,'targets',c.rank.targets, ...
    'schemeKeys',{c.schemes.keys},'schemeLabels',{c.schemes.labels}, ...
    'schemeShort',{c.schemes.short},'schemeGroup',{c.schemes.group}, ...
    'cond',reshape([results{:}],nz,nw), ...
    'summaryTable',vertcat(summaryRows{:}));
end

function ext = evalOrLoadExternal(c, tag, wind, z, fnRun)
cacheFile = fullfile(c.rnCacheFolder, sprintf('ext_%s_U%g_z%g_%s.mat', tag, wind, z, c.rnVersion));
if c.rnUseCache && isfile(cacheFile)
    S = load(cacheFile, 'ext');
    ext = S.ext;
    return
end
ext = fnRun();
save(cacheFile, 'ext', '-v7.3');
end

function ext = runExternalOptical(c, gTrue, aTrue, mc, trueBase, q, samples, fnDesign)
t0 = tic;
[pDesign, meta] = fnDesign();
[pEval, rWave] = rd_apply_program(c, gTrue, aTrue, [], pDesign, trueBase);
native = rp_receiver_window(c, gTrue, aTrue, pEval, rWave);
sigRef = max(c.study.positionSigmaM, q.jitter.sigmaIsoM);
minHalf = max(c.wave.receiverHalfWidthM, 5*sigRef + c.rx.apertureRadius);
half = max(minHalf, abs(native.centerXY - q.targetXY) + native.halfWidthM);
pixel = c.rx.apertureRadius / c.wave.pixelsPerRadius;
bins = min(c.wave.maxBins, max(c.wave.minBins, ceil(2*half/pixel)));
cw = c;
cw.spot.mapBins = bins;
pEval.centerXY = q.targetXY;
pEval.receiverHalfWidthM = half;

w = rd_wave(cw, gTrue, aTrue, mc, pEval, rWave);
spot = rp_spot_stats(w);
h = rp_aperture_channel(c, gTrue, w, q.targetXY, samples);

ext = struct( ...
    'x', single(w.x), 'y', single(w.y), 'mapField', single(w.irradianceWm2), ...
    'gainField', single(h.withoutFOV), 'outsideMapFraction', h.outsideMapApertureFraction, ...
    'spot', spot, 'offsetM', norm(spot.centerXY - q.targetXY), ...
    'meta', meta, 'elapsedSeconds', toc(t0));
end

function g = calmGeometry(c)
g = wris_reference(c);
g.sourceLocal = g.RRis.'*(g.pTx-g.pRis);
g.directionLocal = g.RRis.'*g.dTx;
g.hIn = c.ris.thickness*c.optics.screenFraction;
g.hOut = c.ris.thickness-g.hIn;
g.zTop = c.ris.thickness;
g.time = 0;
end

function tx = buildTx(c, g0, pAim)
dTx = g0.dTx; RTx = g0.RTx;
if c.tx.trackBoard
    dTx = (pAim - g0.pTx)/norm(pAim - g0.pTx);
    v = cross(g0.dTx, dTx); s = norm(v);
    if s >= 1e-12
        K = [0 -v(3) v(2); v(3) 0 -v(1); -v(2) v(1) 0]/s;
        Q = eye(3) + sin(atan2(s,dot(g0.dTx,dTx)))*K + (1-dot(g0.dTx,dTx))*(K*K);
        RTx = Q * g0.RTx;
    end
end
tx = struct('position',g0.pTx,'direction',dTx,'rotation',RTx);
end

function Pout = crossingDBm(powerDBm,y,target)
Pout = Inf;
y = double(y(:)).';
k = find(y<=target,1);
if isempty(k), return; end
if k==1, Pout = powerDBm(1); return; end
a = log10(max(y(k-1),realmin));
b = log10(max(y(k),realmin));
if abs(b-a)<1e-15
    t = 0;
else
    t = (log10(target)-a)/(b-a);
end
Pout = powerDBm(k-1)+t*(powerDBm(k)-powerDBm(k-1));
end
