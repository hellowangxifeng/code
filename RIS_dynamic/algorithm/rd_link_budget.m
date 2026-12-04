function b = rd_link_budget(c,g,base,target,rx,jitterCov,ocean,atmosphere,biasM)
%RD_LINK_BUDGET Pre-field optical and channel parameters for direct phase design.
%   b = rd_link_budget(c,g,base,target,rx,jitterCov,ocean,atmosphere)
%   Collects all pre-parameters of Section 1.2 before any complex-field run:
%     eta         fraction of 1 W source power delivered into the ballistic spot
%     kappaCos    tilted-aperture area projection E[cos psi | psi <= Theta] / s_Z
%     pF          exact Rice FOV outage floor P(psi > Theta)
%     Pth         OOK outage threshold sigma_n * sqrt(gamma_th) / R
%     beamletRadiusM  single-tile second-moment radius R_b(L) on the RX plane
%     widthBounds [w_min, w_max] from feasibility and reachable-cone headroom
%     sigmaEffM   isotropic effective jitter sqrt(trace(Sigma_eff)/2)
%     jitterShape 2x2 normalized anisotropy matrix Sigma_eff^(1/2) / sigmaEffM
%     fading      cached EGG x Gamma-Gamma response table + tail slope fit
%   biasM (optional) deterministic spot-centre offset |d_0| (m), e.g. one
%   realised pose-prediction residual: the radial offset is then Rice
%   distributed (Section 1.8, issue 4) instead of Rayleigh.
if nargin<5, rx = []; end
if nargin<9 || isempty(biasM), biasM = 0; end
if nargin<6 || isempty(jitterCov)
    jitterCov = (c.study.positionSigmaM^2)*eye(2);
end
if nargin<7 || isempty(ocean), ocean = c.study.turbulence; end
if nargin<8 || isempty(atmosphere), atmosphere = c.study.atmosphere; end

target = reshape(target,1,2);
centroid = sum(base.referenceXY.*base.weights,1);
par = rp_paraxial(c,g,centroid,target);
qCenter = par.q(1,:);
A0 = par.A(:,:,1);
B0 = par.B(:,:,1);
H0 = sum(base.incomingH.*reshape(base.weights,1,1,[]),3);
M0 = A0+H0;

Tga = rp_fresnel(c.optics.nGlass,c.optics.nAir,qCenter);
eta = (base.coveredDirectPowerW/c.source.power)*Tga;

origin = [g.pRis(1:2).',g.pRis(3)+c.ris.thickness];
rayVec = [target-origin(1:2),g.rxPlaneZ-origin(3)];
slantM = norm(rayVec);
ray = rayVec/max(slantM,realmin);
sZ = max(ray(3),1e-6);

theta = c.study.fovHalfAngleRad;
if ~isempty(rx) && isfield(rx,'psi') && ~isempty(rx.psi)
    pF = rx.fovOutageExact;
    inFov = double(rx.psi(:))<=theta;
    meanCos = mean(max(0,cos(double(rx.psi(inFov)))));
else
    if c.study.angleSigmaRad>0
        pF = ncx2cdf((theta/c.study.angleSigmaRad)^2,2, ...
            sum(c.study.angleBiasRad.^2)/c.study.angleSigmaRad^2,'upper');
        meanPsi2 = min(theta^2,sum(c.study.angleBiasRad.^2)+2*c.study.angleSigmaRad^2);
        meanCos = max(0,1-0.5*meanPsi2);
    else
        psi0 = norm(c.study.angleBiasRad);
        pF = double(psi0>theta);
        meanCos = max(0,cos(psi0));
    end
end
kappaCos = meanCos/sZ;

% Single-tile beamlet radius R_b(L): geometric curvature footprint + diffraction core
ap = c.array.apertureM(:);
invB = B0\eye(2);
covGeo = invB*M0*diag(ap.^2/12)*M0.'*invB.';
covDiff = invB*diag((0.36*c.source.wavelength./ap).^2)*invB.';
covBeam = 0.5*(covGeo+covGeo.'+covDiff+covDiff.');
beamletRadiusM = sqrt(max(0,2*trace(covBeam)));

% Reachable cone headroom -> maximum unsaturated spot width w_max
[~,cone] = rd_rx_direction(c,base);
slackQ = max(0,min(qCenter-cone.lo,cone.hi-qCenter));
rowNorms = [norm(B0(1,:)),norm(B0(2,:))];
maxRadiusM = min(slackQ./max(rowNorms,1e-9));
wMin = c.study.minimumWidthM;
wMax = max(wMin,min(1.5,maxRadiusM));

% Effective jitter decomposition: Sigma_eff = sigmaEff^2 * S * S', trace(S*S')/2 = 1
jitterCov = 0.5*(jitterCov+jitterCov.');
[Vj,Dj] = eig(jitterCov);
eigVals = max(diag(Dj),1e-12);
sigmaEffM = sqrt(0.5*sum(eigVals));
jitterShape = Vj*diag(sqrt(eigVals)/max(sigmaEffM,1e-9))*Vj.';
axisRatioJitter = sqrt(max(eigVals)/min(eigVals));
% Keep target spot axis ratio safely within c.study.maximumAxisRatio
maxSpotAxis = max(1,0.92*c.study.maximumAxisRatio);
if axisRatioJitter>maxSpotAxis
    capped = min(sqrt(eigVals),sqrt(min(eigVals))*maxSpotAxis);
    scaleCap = sqrt(0.5*sum(capped.^2));
    jitterShape = Vj*diag(capped/scaleCap)*Vj.';
end

cc = c;
cc.study.turbulence = ocean;
cc.study.atmosphere = atmosphere;
fading = rp_fading_response(cc,c.metrics.order);
if ~fading.deterministic && ~isfield(fading,'berPP')
    fading.berPP = pchip(fading.logPower,fading.ber);
    fading.cdfPP = pchip(fading.logPower,fading.cdf);
end
Pth = fading.threshold;
[kappaH,nuH,kappaB] = fitFadingTail(c,fading);

% 128-point Gauss-Legendre quadrature on the radial offset d in [0, d_0 + 6.5*sigma]:
% Rayleigh (d_0 = 0) or Rice (d_0 > 0) density, smooth in w.
[glNodes,glWeights] = rp_gauss_legendre(128);
s = max(sigmaEffM,1e-9);
dMax = biasM+6.5*s;
dNodes = 0.5*(glNodes(:)+1)*dMax;
pdf = (dNodes/s^2).*exp(-0.5*((dNodes-biasM)/s).^2).*besseli(0,dNodes*biasM/s^2,1);
dWeights = 0.5*glWeights(:)*dMax.*pdf;
tailMass = max(0,1-sum(dWeights));

b = struct('eta',eta,'Tga',Tga,'kappaCos',kappaCos,'sZ',sZ,'slantM',slantM, ...
    'apertureRadiusM',c.rx.apertureRadius,'pF',pF,'Pth',Pth, ...
    'responsivityAW',c.study.responsivityAW,'noiseStdA',c.study.noiseStdA, ...
    'snrThreshold',c.study.snrThreshold,'beamletRadiusM',beamletRadiusM, ...
    'beamletSigmaM',max(1e-4,0.5*beamletRadiusM),'widthBounds',[wMin,wMax], ...
    'maxUnsaturatedRadiusM',maxRadiusM,'cone',cone,'qCenter',qCenter, ...
    'B0',B0,'M0',M0,'jitterCov',jitterCov,'sigmaEffM',sigmaEffM,'biasM',biasM, ...
    'jitterShape',jitterShape,'dNodes',dNodes,'dWeights',dWeights, ...
    'dTailMass',tailMass,'fading',fading,'kappaH',kappaH,'nuH',nuH, ...
    'kappaB',kappaB,'ocean',ocean,'atmosphere',atmosphere);
end

function [kappaH,nuH,kappaB] = fitFadingTail(c,fading)
% Fit F_H(x) ~ kappa_H * x^nu_H in the deep-fade regime F_H in [1e-4, 2e-2].
if fading.deterministic
    kappaH = 1;
    nuH = 1;
    kappaB = 2/sqrt(2*pi*c.study.snrThreshold);
    return
end
P = 10.^fading.logPower(:);
x = fading.threshold./P;
F = fading.cdf(:);
mask = F>=1e-4 & F<=2e-2 & x>0 & isfinite(x);
if nnz(mask)>=4
    lx = log(x(mask));
    lF = log(F(mask));
    poly = polyfit(lx,lF,1);
    nuH = max(0.5,min(4.0,poly(1)));
    % For 1-parameter exponential approximation (nu=1) around F ~ 1e-3:
    [~,idx] = min(abs(F-1e-3));
    kappaH = max(1e-3,F(idx)/max(x(idx),realmin));
else
    nuH = 1;
    kappaH = 0.75;
end
kappaB = 2*kappaH/sqrt(2*pi*c.study.snrThreshold);
end
