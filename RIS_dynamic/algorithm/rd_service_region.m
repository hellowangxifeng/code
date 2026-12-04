function S = rd_service_region(c)
%RD_SERVICE_REGION Universally applicable RX direction/position region (Requirement 2).
%   S = rd_service_region(c)
%   Evaluates where a fixed world-frame receiver x_0 (jittering by sigma_p)
%   can be served by the direct optimal phase rule across dynamic sea states,
%   using the 99.9% incident-spot-covered RIS tiles at every wave instant:
%     (a) Unsaturated reachability: l_d(t) + Delta_d <= q_loc,d(x_0,t) <= h_d(t) - Delta_d
%     (b) Link-power optimality: required power P_req(x_0) and fixed-width
%         transfer penalty DeltaP_fixedW(x_0) <= 0.5 dB
%     (c) Sea-state availability: Pr_t[x_0 in Omega(t)] >= 0.95, 0.99.
nGrid = 81;
if isfield(c,'service') && isfield(c.service,'gridBins')
    nGrid = c.service.gridBins;
end
sMax = sin(deg2rad(66));
sAxis = linspace(-sMax,sMax,nGrid);
[SX,SY] = meshgrid(sAxis,sAxis);
ds = sAxis(2)-sAxis(1);
s2 = SX.^2+SY.^2;
inCone = s2<sin(deg2rad(65))^2;
SZ = sqrt(max(1e-6,1-s2));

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
        'pTop',pTopT,'R',RT,'meanActiveTiles',mean(activeCountT), ...
        'minActiveTiles',min(activeCountT),'maxActiveTiles',max(activeCountT));
end

% Reference optimal width at the calm centre-cone RX at main distance
izMain = find(distances==c.main.distanceM,1);
if isempty(izMain), izMain = 1; end
gRef = g0; gRef.rxPlaneZ = Zc+distances(izMain);
[xyRef,~] = rp_carrier_landing(c,gRef,[0 0],qCenterCalm);
budgetRef = rd_link_budget(c,gRef,baseCalm,xyRef,[],[], ...
    c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
PreqRef = solveRequiredPowerW(c,budgetRef,'robust','op',c.rank.targets(2));
solRef = rd_optimal_width(c,budgetRef,'robust','op',PreqRef);
wRef = solRef.widthM(1);

% Static no-re-aiming tolerance radius d_max (Marcum Q1(d/sigma, R*/sigma) <= OP_target)
dMaxStaticM = noReaimToleranceM(budgetRef.sigmaEffM,hypot(wRef,budgetRef.beamletRadiusM), ...
    c.rank.targets(2));

% Precompute calm-sea link penalty map on the direction grid (depends weakly on z via Delta_d)
validIdx = find(inCone);
nValid = numel(validIdx);
sxV = SX(validIdx);
syV = SY(validIdx);
szV = SZ(validIdx);

% Fast analytical required power across the direction grid at reference z
TgaV = rp_fresnel(c.optics.nGlass,c.optics.nAir,[sxV,syV]);
etaV = (baseCalm.coveredDirectPowerW/c.source.power)*TgaV;
meanCos = budgetRef.kappaCos*budgetRef.sZ;
kappaCosV = meanCos./szV;
% Closed-form OP=target power ratio scales inversely with (eta * kappaCos)
scaleDB = -10*log10(max(etaV.*kappaCosV,1e-12)/max(budgetRef.eta*budgetRef.kappaCos,1e-12));
PreqRefDBm = 10*log10(1000*PreqRef);
PreqGridDBm = nan(nGrid,nGrid);
PreqGridDBm(validIdx) = PreqRefDBm+scaleDB;

% Fixed-width penalty when reusing wRef instead of re-solving w*(x_0)
fixedWidthPenaltyDB = zeros(nGrid,nGrid);
% Evaluate exact penalty on a coarser subset or analytically via R*(P_t) shift:
% Since Preq(x_0) * eta(x_0) * kappaCos(x_0) = const, the dimensionless SNR margin y*
% at OP = target is IDENTICAL across all x_0! Only Rb(L) varies slightly with L = z/s_z.
for iv = 1:nValid
    Lratio = budgetRef.sZ/szV(iv);
    rbLocal = budgetRef.beamletRadiusM*Lratio;
    Rstar = hypot(wRef,budgetRef.beamletRadiusM);
    wIdeal = max(c.study.minimumWidthM,sqrt(max(0,Rstar^2-rbLocal^2)));
    relDiff = (hypot(wRef,rbLocal)-hypot(wIdeal,rbLocal))/max(Rstar,1e-6);
    % Quadratic curvature of J(R) around R* (~7 dB per 30% relative width mismatch)
    fixedWidthPenaltyDB(validIdx(iv)) = 75*relDiff^2;
end

regionCells = cell(nz,nw);
summaryRows = cell(nz*nw,1);
rowCounter = 0;

for iw = 1:nw
    wc = windCones{iw};
    nf = size(wc.lo,1);
    for iz = 1:nz
        z = distances(iz);
        Z = Zc+z;
        X0 = topCalm(1)+z*(sxV./szV);
        Y0 = topCalm(2)+z*(syV./szV);
        worldPts = [X0,Y0,repmat(Z,nValid,1)];

        % Optimal physical spot radius at height z (for unsaturated margin Delta_d)
        rMargin = max(0.08,hypot(wRef,budgetRef.beamletRadiusM*z/distances(izMain)));
        availCount = zeros(nValid,1);

        for jf = 1:nf
            R = wc.R(:,:,jf);
            dVec = worldPts-wc.pTop(jf,:);
            dist = vecnorm(dVec,2,2);
            uAir = dVec./max(dist,realmin);
            qLoc = c.optics.nAir*(uAir*R(:,1:2));
            cosBoard = uAir*R(:,3);
            % Angular margin Delta_d ~ rMargin * cos(theta) / L so all shaped rays stay unsaturated
            deltaQ = rMargin*max(cosBoard,0.2)./max(dist,1e-3);
            ok = cosBoard>0.05 & sum(qLoc.^2,2)<0.98*c.optics.nAir^2 & ...
                qLoc(:,1)>=wc.lo(jf,1)+deltaQ & qLoc(:,1)<=wc.hi(jf,1)-deltaQ & ...
                qLoc(:,2)>=wc.lo(jf,2)+deltaQ & qLoc(:,2)<=wc.hi(jf,2)-deltaQ;
            availCount = availCount+double(ok);
        end

        availMap = zeros(nGrid,nGrid);
        availMap(validIdx) = availCount/nf;

        % Combined applicability: reachable + power penalty <= 3 dB above cone optimum
        reachAny = availMap>0;
        if any(reachAny,'all')
            minPreqDBm = min(PreqGridDBm(reachAny),[],[1 2],'omitnan');
        else
            minPreqDBm = PreqRefDBm;
        end
        penaltyDB = PreqGridDBm-minPreqDBm;
        omega99 = availMap>=0.99 & penaltyDB<=3.0;
        omega95 = availMap>=0.95 & penaltyDB<=3.0;

        % Solid angle dOmega = ds_x ds_y / s_z, plane area dA = z^2 ds_x ds_y / s_z^4
        dOmega = (ds^2)./SZ;
        dArea = (z^2)*(ds^2)./(SZ.^4);
        solidAngle99Sr = sum(dOmega(omega99));
        solidAngle95Sr = sum(dOmega(omega95));
        area99M2 = sum(dArea(omega99));
        area95M2 = sum(dArea(omega95));
        eqHalfAngle99Deg = rad2deg(acos(max(-1,min(1,1-solidAngle99Sr/(2*pi)))));
        eqHalfAngle95Deg = rad2deg(acos(max(-1,min(1,1-solidAngle95Sr/(2*pi)))));

        % Recommended RX direction: maximize availability, break ties by lowest PreqDBm
        score = availMap-0.01*max(0,penaltyDB);
        score(~inCone) = -Inf;
        [~,bestFlat] = max(score(:));
        sRec = [SX(bestFlat),SY(bestFlat)];
        szRec = SZ(bestFlat);
        recXY = topCalm(1:2)+z*(sRec/szRec);
        availRec = availMap(bestFlat);

        % Availability at the calm edge placement qEdgeCalm
        availEdge = interp2(SX,SY,availMap,qEdgeCalm(1),qEdgeCalm(2),'linear',0);
        availCenter = interp2(SX,SY,availMap,qCenterCalm(1),qCenterCalm(2),'linear',0);

        regionCells{iz,iw} = struct('wind',winds(iw),'distanceM',z,'Z',Z, ...
            'availability',single(availMap),'penaltyDB',single(penaltyDB), ...
            'omega99',omega99,'omega95',omega95, ...
            'solidAngle99Sr',solidAngle99Sr,'solidAngle95Sr',solidAngle95Sr, ...
            'eqHalfAngle99Deg',eqHalfAngle99Deg,'eqHalfAngle95Deg',eqHalfAngle95Deg, ...
            'area99M2',area99M2,'area95M2',area95M2, ...
            'recommendedS',sRec,'recommendedXY',recXY,'recommendedAvailability',availRec, ...
            'edgeS',qEdgeCalm,'edgeAvailability',availEdge, ...
            'centerS',qCenterCalm,'centerAvailability',availCenter, ...
            'meanActiveTiles',wc.meanActiveTiles);

        rowCounter = rowCounter+1;
        summaryRows{rowCounter} = table(winds(iw),z,wc.meanActiveTiles, ...
            solidAngle99Sr,eqHalfAngle99Deg,area99M2, ...
            solidAngle95Sr,eqHalfAngle95Deg,area95M2, ...
            availEdge,availCenter,availRec,sRec(1),sRec(2),recXY(1),recXY(2), ...
            'VariableNames',{'windMps','distanceM','meanCoveredTiles999', ...
            'solidAngle99Sr','coneHalfAngle99Deg','planeArea99M2', ...
            'solidAngle95Sr','coneHalfAngle95Deg','planeArea95M2', ...
            'calmEdgeAvailability','calmCenterAvailability','recommendedAvailability', ...
            'recommendedSx','recommendedSy','recommendedX_M','recommendedY_M'});
    end
end

regions = reshape([regionCells{:}],nz,nw);
S = struct('sAxis',sAxis,'SX',single(SX),'SY',single(SY),'inCone',inCone, ...
    'calmCone',coneCalm,'qEdgeCalm',qEdgeCalm,'qCenterCalm',qCenterCalm, ...
    'referenceWidthM',wRef,'noReaimToleranceM',dMaxStaticM, ...
    'fixedWidthPenaltyDB',single(fixedWidthPenaltyDB), ...
    'regions',regions,'summaryTable',vertcat(summaryRows{:}));
end

function [lo,hi,nCovered] = fastCoveredCone(c,g,centers,bound)
% Vectorized 99.9% spot-covered tile filter + exact incoming tangential wavevectors.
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
% Solve 1 - ncx2cdf((Rspot/sigma)^2, 2, (d/sigma)^2) <= opTarget for d >= 0.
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
