function S = rd_service_region(c)
%RD_SERVICE_REGION Universally applicable RX direction/position region (Requirement 2).
%   S = rd_service_region(c)
%   For every wind speed U and every RX height z, evaluates where a fixed
%   world-frame receiver x_0 (jittering by sigma_p) is validly served by the
%   direct optimal phase synthesis using the 99.9% spot-covered RIS tiles:
%     (a) Unsaturated reachability at wave instant t_k:
%         l_d(t_k) + Delta_d(x_0,z,t_k) <= q_loc,d(x_0,z,t_k) <= h_d(t_k) - Delta_d
%     (b) Link optimality at height z (solved numerically per height, no heuristic fit):
%         * fixed-width transfer penalty:
%             DeltaP_fixedW(x_0,z) = P_req(w*(x_ref,z); x_0,z) - P_req(w*(x_0,z); x_0,z)
%             <= c.service.maxFixedWidthPenaltyDB (default 0.5 dB, Section 2.1(b))
%         * excess Fresnel/projection location loss:
%             DeltaP_loc(x_0,z) = P_req(w*(x_0,z); x_0,z) - min_Omega P_req(w*; .,z)
%             <= c.service.maxLocationLossDB (default 3.0 dB, Section 2.4)
%     (c) Sea-state availability across time:
%         Pr_t[x_0 in Omega_reach(t)] >= 0.99 (Omega_99) or >= 0.95 (Omega_95).
nGrid = 81;
maxFixedWDB = 0.5;
maxLocLossDB = 3.0;
if isfield(c,'service')
    if isfield(c.service,'gridBins'), nGrid = c.service.gridBins; end
    if isfield(c.service,'maxFixedWidthPenaltyDB')
        maxFixedWDB = c.service.maxFixedWidthPenaltyDB;
    end
    if isfield(c.service,'maxLocationLossDB')
        maxLocLossDB = c.service.maxLocationLossDB;
    end
end

sMax = sin(deg2rad(66));
sAxis = linspace(-sMax,sMax,nGrid);
[SX,SY] = meshgrid(sAxis,sAxis);
ds = sAxis(2)-sAxis(1);
s2 = SX.^2+SY.^2;
inCone = s2<sin(deg2rad(65))^2;
SZ = sqrt(max(1e-6,1-s2));
validIdx = find(inCone);
nValid = numel(validIdx);
sxV = SX(validIdx);
syV = SY(validIdx);
szV = SZ(validIdx);

g0 = calmBoardGeometry(c);
Zc = g0.pRis(3)+g0.hIn;
topCalm = [g0.pRis(1:2).',g0.pRis(3)+c.ris.thickness];
baseCalm = rd_active_tiles(c,g0);
[qEdgeCalm,coneCalm] = rd_rx_direction(c,baseCalm);
cCenter = c; cCenter.rx.coneAnchor = 'center';
qCenterCalm = rd_rx_direction(cCenter,baseCalm);

bound = coneCalm.bound;
winds = c.sea.windsMps;
distances = c.scene.distancesM;
nw = numel(winds);
nz = numel(distances);

% Precompute time-series of 99.9%-covered reachable intervals [lo(t), hi(t)] per wind
windCones = cell(1,nw);
for iw = 1:nw
    m = rd_motion(c,winds(iw),c.ris.seed);
    nt = numel(m.t);
    stride = max(1,floor(nt/400));
    frames = 1:stride:nt;
    nf = numel(frames);
    loT = zeros(nf,2);
    hiT = zeros(nf,2);
    pTopT = zeros(nf,3);
    RT = zeros(3,3,nf);
    activeCountT = zeros(nf,1);
    for jf = 1:nf
        k = frames(jf);
        pRis = m.bottomCenter(:,k);
        R = m.rotationMatrix(:,:,k);
        gk = g0;
        gk.pRis = pRis;
        gk.RRis = R;
        if c.tx.trackBoard
            dTx = (pRis-g0.pTx)/norm(pRis-g0.pTx);
            gk.dTx = dTx;
            gk.RTx = alignVectors(g0.dTx,dTx)*g0.RTx;
        end
        gk.sourceLocal = R.'*(gk.pTx-pRis);
        gk.directionLocal = R.'*gk.dTx;
        [lo,hi,nCov] = fastCoveredCone(c,gk,baseCalm.allCenters,bound);
        loT(jf,:) = lo;
        hiT(jf,:) = hi;
        pTopT(jf,:) = pRis.'+c.ris.thickness*R(:,3).';
        RT(:,:,jf) = R;
        activeCountT(jf) = nCov;
    end
    windCones{iw} = struct('wind',winds(iw),'frames',frames,'lo',loT,'hi',hiT, ...
        'pTop',pTopT,'R',RT,'meanActiveTiles',mean(activeCountT));
end

regionCells = cell(nz,nw);
summaryRows = cell(nz*nw,1);
rowCounter = 0;
heightInfo = repmat(struct('distanceM',0,'referenceWidthM',0,'noReaimToleranceM',0),1,nz);

% Solve per height z: exact reference width, availability across winds, and exact P_req maps
for iz = 1:nz
    z = distances(iz);
    Z = Zc+z;
    gz = g0;
    gz.rxPlaneZ = Z;
    [xyRef,~] = rp_carrier_landing(c,gz,[0 0],qCenterCalm);
    budgetRef = rd_link_budget(c,gz,baseCalm,xyRef,[],[], ...
        c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
    PreqRefW = solveRequiredPowerW(c,budgetRef,'robust','op',c.rank.targets(2));
    solRef = rd_optimal_width(c,budgetRef,'robust','op',PreqRefW);
    wRefZ = solRef.widthM(1);
    rSpotRefZ = hypot(wRefZ,budgetRef.beamletRadiusM);
    dMaxZ = noReaimToleranceM(budgetRef.sigmaEffM,rSpotRefZ,c.rank.targets(2));
    heightInfo(iz) = struct('distanceM',z,'referenceWidthM',wRefZ,'noReaimToleranceM',dMaxZ);

    X0 = topCalm(1)+z*(sxV./szV);
    Y0 = topCalm(2)+z*(syV./szV);
    worldPts = [X0,Y0,repmat(Z,nValid,1)];

    % 1. Compute sea-state reachability map for every wind at height z
    availByWind = cell(1,nw);
    everReachable = false(nValid,1);
    for iw = 1:nw
        wc = windCones{iw};
        nf = size(wc.lo,1);
        availCount = zeros(nValid,1);
        for jf = 1:nf
            R = wc.R(:,:,jf);
            dVec = worldPts-wc.pTop(jf,:);
            dist = vecnorm(dVec,2,2);
            uAir = dVec./max(dist,realmin);
            qLoc = c.optics.nAir*(uAir*R(:,1:2));
            cosBoard = uAir*R(:,3);
            deltaQ = rSpotRefZ*max(cosBoard,0.2)./max(dist,1e-3);
            ok = cosBoard>0.05 & sum(qLoc.^2,2)<0.98*c.optics.nAir^2 & ...
                qLoc(:,1)>=wc.lo(jf,1)+deltaQ & qLoc(:,1)<=wc.hi(jf,1)-deltaQ & ...
                qLoc(:,2)>=wc.lo(jf,2)+deltaQ & qLoc(:,2)<=wc.hi(jf,2)-deltaQ;
            availCount = availCount+double(ok);
        end
        av = availCount/nf;
        availByWind{iw} = av;
        everReachable = everReachable | (av>0);
    end
    % Also include the calm cone so calm reference diagnostics are always populated
    inCalmBox = sxV>=coneCalm.lo(1) & sxV<=coneCalm.hi(1) & ...
        syV>=coneCalm.lo(2) & syV<=coneCalm.hi(2);
    evalSub = find(everReachable | inCalmBox);

    % 2. Exact numerical P_req(w*(x_0,z); x_0,z) and P_req(w_ref(z); x_0,z) at height z
    [PreqOptV,PreqFixedV] = exactHeightPowerMaps(c,gz,baseCalm,budgetRef,wRefZ, ...
        X0,Y0,sxV,syV,szV,evalSub);

    PreqOptGrid = nan(nGrid,nGrid);
    PreqFixedGrid = nan(nGrid,nGrid);
    PreqOptGrid(validIdx) = PreqOptV;
    PreqFixedGrid(validIdx) = PreqFixedV;
    fixedPenaltyGrid = max(0,PreqFixedGrid-PreqOptGrid);

    % 3. Assemble per-wind service region at height z
    dOmega = (ds^2)./SZ;
    dArea = (z^2)*(ds^2)./(SZ.^4);
    for iw = 1:nw
        availMap = zeros(nGrid,nGrid);
        availMap(validIdx) = availByWind{iw};
        reachMask = availMap>0 & isfinite(PreqOptGrid);
        if any(reachMask,'all')
            minPreqDBm = min(PreqOptGrid(reachMask),[],[1 2],'omitnan');
        else
            minPreqDBm = 10*log10(1000*PreqRefW);
        end
        locLossGrid = PreqOptGrid-minPreqDBm;

        % Joint applicability (Conditions a, b, c):
        %   availability >= 1-eps, fixed-width penalty <= 0.5 dB, location loss <= 3.0 dB
        qualifiesB = isfinite(fixedPenaltyGrid) & fixedPenaltyGrid<=maxFixedWDB & ...
            isfinite(locLossGrid) & locLossGrid<=maxLocLossDB;
        omega99 = availMap>=0.99 & qualifiesB;
        omega95 = availMap>=0.95 & qualifiesB;

        solidAngle99Sr = sum(dOmega(omega99));
        solidAngle95Sr = sum(dOmega(omega95));
        area99M2 = sum(dArea(omega99));
        area95M2 = sum(dArea(omega95));
        eqHalfAngle99Deg = rad2deg(acos(max(-1,min(1,1-solidAngle99Sr/(2*pi)))));
        eqHalfAngle95Deg = rad2deg(acos(max(-1,min(1,1-solidAngle95Sr/(2*pi)))));

        if any(omega95,'all')
            maxFixedPen95 = max(fixedPenaltyGrid(omega95),[],[1 2],'omitnan');
        elseif any(reachMask,'all')
            maxFixedPen95 = min(fixedPenaltyGrid(reachMask),[],[1 2],'omitnan');
        else
            maxFixedPen95 = NaN;
        end

        score = availMap-0.01*max(0,locLossGrid)-0.02*max(0,fixedPenaltyGrid);
        score(~inCone | ~isfinite(score)) = -Inf;
        [~,bestFlat] = max(score(:));
        sRec = [SX(bestFlat),SY(bestFlat)];
        szRec = SZ(bestFlat);
        recXY = topCalm(1:2)+z*(sRec/szRec);
        availRec = availMap(bestFlat);

        availEdge = interp2(SX,SY,availMap,qEdgeCalm(1),qEdgeCalm(2),'linear',0);
        availCenter = interp2(SX,SY,availMap,qCenterCalm(1),qCenterCalm(2),'linear',0);

        regionCells{iz,iw} = struct('wind',winds(iw),'distanceM',z,'Z',Z, ...
            'referenceWidthM',wRefZ,'noReaimToleranceM',dMaxZ, ...
            'availability',single(availMap), ...
            'requiredPowerOptDBm',single(PreqOptGrid), ...
            'fixedWidthPenaltyDB',single(fixedPenaltyGrid), ...
            'locationLossDB',single(locLossGrid), ...
            'omega99',omega99,'omega95',omega95, ...
            'solidAngle99Sr',solidAngle99Sr,'solidAngle95Sr',solidAngle95Sr, ...
            'eqHalfAngle99Deg',eqHalfAngle99Deg,'eqHalfAngle95Deg',eqHalfAngle95Deg, ...
            'area99M2',area99M2,'area95M2',area95M2, ...
            'maxFixedWidthPenalty95DB',maxFixedPen95, ...
            'recommendedS',sRec,'recommendedXY',recXY,'recommendedAvailability',availRec, ...
            'edgeS',qEdgeCalm,'edgeAvailability',availEdge, ...
            'centerS',qCenterCalm,'centerAvailability',availCenter, ...
            'meanActiveTiles',windCones{iw}.meanActiveTiles);

        rowCounter = rowCounter+1;
        summaryRows{rowCounter} = table(winds(iw),z,windCones{iw}.meanActiveTiles, ...
            100*wRefZ,100*dMaxZ,maxFixedPen95, ...
            solidAngle99Sr,eqHalfAngle99Deg,area99M2, ...
            solidAngle95Sr,eqHalfAngle95Deg,area95M2, ...
            availEdge,availCenter,availRec,sRec(1),sRec(2),recXY(1),recXY(2), ...
            'VariableNames',{'windMps','distanceM','meanCoveredTiles999', ...
            'refOptimalWidthCm','noReaimToleranceCm','maxFixedWidthPenalty95DB', ...
            'solidAngle99Sr','coneHalfAngle99Deg','planeArea99M2', ...
            'solidAngle95Sr','coneHalfAngle95Deg','planeArea95M2', ...
            'calmEdgeAvailability','calmCenterAvailability','recommendedAvailability', ...
            'recommendedSx','recommendedSy','recommendedX_M','recommendedY_M'});
    end
end

izMain = find(distances==c.main.distanceM,1);
if isempty(izMain), izMain = 1; end
regions = reshape([regionCells{:}],nz,nw);
S = struct('sAxis',sAxis,'SX',single(SX),'SY',single(SY),'inCone',inCone, ...
    'calmCone',coneCalm,'qEdgeCalm',qEdgeCalm,'qCenterCalm',qCenterCalm, ...
    'maxFixedWidthPenaltyDB',maxFixedWDB,'maxLocationLossDB',maxLocLossDB, ...
    'heightInfo',heightInfo, ...
    'referenceWidthM',heightInfo(izMain).referenceWidthM, ...
    'noReaimToleranceM',heightInfo(izMain).noReaimToleranceM, ...
    'regions',regions,'summaryTable',vertcat(summaryRows{:}));
end

function [PreqOptV,PreqFixedV] = exactHeightPowerMaps(c,gz,baseCalm,budgetRef,wRefZ, ...
    X0,Y0,sxV,syV,szV,evalSub)
% Vectorized exact numerical solver for P_req(w*(x_0,z); x_0,z) and P_req(w_ref(z); x_0,z).
PreqOptV = nan(numel(X0),1);
PreqFixedV = nan(numel(X0),1);
if isempty(evalSub), return; end

nSub = numel(evalSub);
centroid = sum(baseCalm.referenceXY.*baseCalm.weights,1);
par = rp_paraxial(c,gz,centroid,[X0(evalSub),Y0(evalSub)]);
H0 = sum(baseCalm.incomingH.*reshape(baseCalm.weights,1,1,[]),3);
ap = c.array.apertureM(:);
rbSub = zeros(nSub,1);
wMaxSub = zeros(nSub,1);
cone = budgetRef.cone;
wMin = c.study.minimumWidthM;
for u = 1:nSub
    B0 = par.B(:,:,u);
    M0 = par.A(:,:,u)+H0;
    invB = B0\eye(2);
    covGeo = invB*M0*diag(ap.^2/12)*M0.'*invB.';
    covDiff = invB*diag((0.36*c.source.wavelength./ap).^2)*invB.';
    covBeam = 0.5*(covGeo+covGeo.'+covDiff+covDiff.');
    rbSub(u) = sqrt(max(0,2*trace(covBeam)));
    qC = par.q(u,:);
    slackQ = max(0,min(qC-cone.lo,cone.hi-qC));
    rowNorms = [norm(B0(1,:)),norm(B0(2,:))];
    wMaxSub(u) = max(wMin,min(1.0,min(slackQ./max(rowNorms,1e-9))));
end

TgaSub = rp_fresnel(c.optics.nGlass,c.optics.nAir,par.q);
etaSub = (baseCalm.coveredDirectPowerW/c.source.power)*TgaSub(:);
meanCos = budgetRef.kappaCos*budgetRef.sZ;
kappaSub = meanCos./szV(evalSub);
scaleFactor = (etaSub.*kappaSub)/max(budgetRef.eta*budgetRef.kappaCos,realmin);   % nSub x 1

% Build 2D normalized gain lookup over (w, sigma_b) at height z using rd_spot_model
sbSub = max(2e-3,0.5*rbSub);
sbMin = min(sbSub)*0.98;
sbMax = max(sbSub)*1.02+1e-5;
nSb = 7;
sbKnots = linspace(sbMin,sbMax,nSb);

wHi = min(0.60,max([wMaxSub(:);wRefZ*1.35;0.35]));
nW = 17;
wKnots = unique([linspace(wMin,wHi,nW-1),wRefZ]);
nW = numel(wKnots);
nd = numel(budgetRef.dNodes);

% G_unit(d; w, sb) for reference eta*kappaCos; scale per x_0 by scaleFactor(u)
GTable = zeros(nd,nW,nSb);
bTmp = budgetRef;
for isb = 1:nSb
    bTmp.beamletSigmaM = sbKnots(isb);
    for iw = 1:nW
        GTable(:,iw,isb) = rd_spot_model(budgetRef.dNodes,'robust',wKnots(iw), ...
            c.study.robustExponent,bTmp);
    end
end

% Interpolate along sbKnots to each point u's exact beamletSigmaM sbSub(u)
[~,idxWRef] = min(abs(wKnots-wRefZ));
GFixedUnit = zeros(nd,nSub);      % nd x nSub at w = wRefZ
GAllUnit = zeros(nd,nW,nSub);     % nd x nW x nSub
for iw = 1:nW
    slice = reshape(GTable(:,iw,:),nd,nSb);
    Ginterp = interp1(sbKnots,slice.',sbSub,'pchip').';
    GAllUnit(:,iw,:) = Ginterp;
    if iw==idxWRef
        GFixedUnit = Ginterp;
    end
end

targetOP = c.rank.targets(2);
fading = budgetRef.fading;
dW = budgetRef.dWeights(:);
tailMass = budgetRef.dTailMass;
pF = budgetRef.pF;

% Vectorized 26-step bisection for P_req(w_ref(z); x_0,z) across all nSub points
loDBm = zeros(1,nSub);
hiDBm = repmat(90,1,nSub);
for it = 1:26
    midDBm = 0.5*(loDBm+hiDBm);
    PtScale = (10.^(midDBm/10)/1000).*scaleFactor.';   % 1 x nSub
    opVal = batchOutage(GFixedUnit,PtScale,fading,dW,tailMass,pF);
    reach = opVal<=targetOP;
    hiDBm(reach) = midDBm(reach);
    loDBm(~reach) = midDBm(~reach);
end
PreqFixedSub = hiDBm.';

% Vectorized 26-step bisection for P_req(w*(x_0,z); x_0,z) minimizing over w <= wMaxSub(u)
loDBm = zeros(1,nSub);
hiDBm = repmat(90,1,nSub);
feasibleW = bsxfun(@le,wKnots(:),wMaxSub(:).'+1e-9);   % nW x nSub
feasibleW(1,:) = true;
for it = 1:26
    midDBm = 0.5*(loDBm+hiDBm);
    PtScale = (10.^(midDBm/10)/1000).*scaleFactor.';   % 1 x nSub
    bestOP = inf(1,nSub);
    for iw = 1:nW
        opW = batchOutage(reshape(GAllUnit(:,iw,:),nd,nSub),PtScale,fading,dW,tailMass,pF);
        allow = feasibleW(iw,:);
        bestOP(allow) = min(bestOP(allow),opW(allow));
    end
    reach = bestOP<=targetOP;
    hiDBm(reach) = midDBm(reach);
    loDBm(~reach) = midDBm(~reach);
end
PreqOptSub = min(PreqFixedSub,hiDBm.');

PreqOptV(evalSub) = PreqOptSub;
PreqFixedV(evalSub) = PreqFixedSub;
void(sxV); void(syV);
end

function op = batchOutage(GUnit,PtScale,fading,dWeights,tailMass,pF)
Pr = bsxfun(@times,GUnit,PtScale);
if fading.deterministic
    cdfMat = double(Pr<fading.threshold);
else
    logPr = log10(max(Pr,realmin));
    logClamped = max(fading.logPower(1),min(fading.logPower(end),logPr));
    cdfMat = ppval(fading.cdfPP,logClamped);
    cdfMat(Pr<=0) = 1.0;
    cdfMat = max(0,min(1,cdfMat));
end
inOp = dWeights.'*cdfMat+tailMass;
op = pF+(1-pF)*inOp;
end

function [lo,hi,nCovered] = fastCoveredCone(c,g,centers,bound)
nw = c.optics.nWater;
ng = c.optics.nGlass;
depth = -g.sourceLocal(3);
sourceRot = g.RRis.'*g.RTx;
axisNormal = sourceRot.'*[0;0;1];

qAxis = nw*g.directionLocal(1:2).';
if norm(qAxis)>=ng, qAxis = (ng*0.99/norm(qAxis))*qAxis; end
bottom = centers-g.hIn*qAxis/sqrt(max(ng^2-sum(qAxis.^2),realmin));
for it = 1:2
    dw = bottom-g.sourceLocal(1:2).';
    lw = sqrt(sum(dw.^2,2)+depth^2);
    qw = nw*dw./lw;
    kg = sqrt(max(ng^2-sum(qw.^2,2),1e-12));
    res = bottom+g.hIn*qw./kg-centers;
    bottom = bottom-res./(1+(g.hIn*nw)./(lw.*kg));
end
dw = bottom-g.sourceLocal(1:2).';
lw = sqrt(sum(dw.^2,2)+depth^2);
qAll = nw*dw./lw;

r = ([bottom,zeros(size(centers,1),1)]-g.sourceLocal.')*sourceRot;
z = r(:,3);
ell = vecnorm(r,2,2);
good = z>0 & ell<=c.mc.maxPath & all(abs(bottom)<=[c.ris.Lx c.ris.Ly]/2,2) & sum(qAll.^2,2)<ng^2;
if ~any(good)
    lo = [Inf Inf]; hi = [-Inf -Inf]; nCovered = 0;
    return
end
div2 = c.source.divergence^2;
ext = c.water.absorption+c.water.scattering;
rg = r(good,:);
zg = z(good);
qg = qAll(good,:);
wTile = exp(-2*sum(rg(:,1:2).^2,2)./(div2*zg.^2)-ext*ell(good)).* ...
    max(rg*axisNormal,0)./zg.^3.*rp_fresnel(nw,ng,qg);
[sortedW,ord] = sort(wTile,'descend');
coverage = 0.999;
if isfield(c.array,'spotCoverage'), coverage = c.array.spotCoverage; end
k = find(cumsum(sortedW)>=coverage*sum(sortedW)-1e-15,1,'first');
if isempty(k), k = numel(sortedW); end
qCov = qg(ord(1:k),:);
nCovered = k;
lo = max(qCov-bound,[],1);
hi = min(qCov+bound,[],1);
end

function Pw = solveRequiredPowerW(c,budget,family,metric,targetRisk)
loDBm = 0; hiDBm = 90;
for it = 1:26
    midDBm = 0.5*(loDBm+hiDBm);
    sol = rd_optimal_width(c,budget,family,metric,10^(midDBm/10)/1000);
    risk = sol.predictedOP(1);
    if strcmp(metric,'aber'), risk = sol.predictedABER(1); end
    if risk<=targetRisk
        hiDBm = midDBm;
    else
        loDBm = midDBm;
    end
end
Pw = 10^(hiDBm/10)/1000;
end

function dMax = noReaimToleranceM(sigma,Rspot,opTarget)
b = (Rspot/max(sigma,1e-9))^2;
miss0 = ncx2cdf(b,2,0,'upper');
if miss0>=opTarget
    dMax = 0;
    return
end
lo = 0; hi = 5*sigma;
for it = 1:30
    mid = 0.5*(lo+hi);
    miss = ncx2cdf(b,2,(mid/sigma)^2,'upper');
    if miss<=opTarget
        lo = mid;
    else
        hi = mid;
    end
end
dMax = lo;
end

function g = calmBoardGeometry(c)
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

function Q = alignVectors(a,b)
v = cross(a,b);
s = norm(v);
if s<1e-12, Q = eye(3); return; end
K = [0 -v(3) v(2); v(3) 0 -v(1); -v(2) v(1) 0]/s;
Q = eye(3)+sin(atan2(s,dot(a,b)))*K+(1-dot(a,b))*(K*K);
end

function void(~)
end
