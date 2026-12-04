function sol = rd_optimal_width(c,budget,family,metric,powerW,options)
%RD_OPTIMAL_WIDTH Closed-form + fast spline-interpolated 1D/2D optimal spot width.
%   sol = rd_optimal_width(c,budget,family,metric,powerW)
%   sol = rd_optimal_width(c,budget,family,metric,powerW,options)
%
%   1. Closed-form asymptotic optimum R_closed(P_t) from SNR margin Lambda
%      and fading tail slope kappa_H / kappa_B, with beamlet deconvolution.
%   2. Smooth PCHIP gain-surface interpolation across [w_min, w_max] + 1D Brent
%      refinement on the exact EGG x GG lookup table (~1.5 ms total).
if nargin<6 || isempty(options), options = struct(); end
optExp = false;
if isfield(options,'optimizeExponent') && ~isempty(options.optimizeExponent)
    optExp = logical(options.optimizeExponent);
elseif isfield(c,'design') && isfield(c.design,'optimizeExponent')
    optExp = logical(c.design.optimizeExponent);
end
exponent0 = c.study.robustExponent;
if isfield(options,'exponent') && ~isempty(options.exponent)
    exponent0 = options.exponent;
end

powerW = powerW(:);
np = numel(powerW);
wMin = budget.widthBounds(1);
wMax = budget.widthBounds(2);

widthM = repmat(wMin,np,1);
closedFormM = repmat(wMin,np,1);
exponentOut = repmat(exponent0,np,1);
predABER = zeros(np,1);
predOP = zeros(np,1);
predMeanPowerW = zeros(np,1);

if strcmp(family,'steering')
    sol = struct('family','steering','metric',metric,'powerW',powerW, ...
        'widthM',zeros(np,1),'closedFormWidthM',zeros(np,1), ...
        'exponent',exponentOut,'predictedABER',nan(np,1), ...
        'predictedOP',nan(np,1),'predictedMeanPowerW',nan(np,1));
    return
end

if strcmp(metric,'mean_power') || wMax<=wMin+1e-6
    G = rd_spot_model(budget.dNodes,family,wMin,exponent0,budget);
    for j = 1:np
        Rclosed = closedFormRadius(budget,metric,powerW(j));
        closedFormM(j) = min(wMax,max(wMin,sqrt(max(wMin^2,Rclosed^2-budget.beamletRadiusM^2))));
        [predABER(j),predOP(j),predMeanPowerW(j)] = evalRisk(G,powerW(j),budget);
    end
    sol = struct('family',family,'metric',metric,'powerW',powerW, ...
        'widthM',widthM,'closedFormWidthM',closedFormM,'exponent',exponentOut, ...
        'predictedABER',predABER,'predictedOP',predOP,'predictedMeanPowerW',predMeanPowerW);
    return
end

if np==1 && ~optExp
    % Fast single-power online path: direct bounded Brent around closed-form w_0 (~8 evals)
    Pt = powerW(1);
    Rclosed = closedFormRadius(budget,metric,Pt);
    w0 = min(wMax,max(wMin,sqrt(max(wMin^2,Rclosed^2-budget.beamletRadiusM^2))));
    closedFormM(1) = w0;
    lo = max(wMin,0.68*w0);
    hi = min(wMax,max(w0+0.06,1.32*w0));
    objFast = @(w) scalarObjective(rd_spot_model(budget.dNodes,family,w,exponent0,budget), ...
        Pt,budget,metric);
    wBest = fminbnd(objFast,lo,hi,optimset('TolX',1e-3,'MaxFunEvals',10,'Display','off'));
    % Safety check against focusing limit wMin at low SNR
    Gbest = rd_spot_model(budget.dNodes,family,wBest,exponent0,budget);
    Gmin = rd_spot_model(budget.dNodes,family,wMin,exponent0,budget);
    if scalarObjective(Gmin,Pt,budget,metric)<scalarObjective(Gbest,Pt,budget,metric)
        wBest = wMin;
        Gbest = Gmin;
    end
    widthM(1) = wBest;
    [predABER(1),predOP(1),predMeanPowerW(1)] = evalRisk(Gbest,Pt,budget);
    sol = struct('family',family,'metric',metric,'powerW',powerW, ...
        'widthM',widthM,'closedFormWidthM',closedFormM,'exponent',exponentOut, ...
        'predictedABER',predABER,'predictedOP',predOP,'predictedMeanPowerW',predMeanPowerW);
    return
end

% Build smooth C^1 PCHIP gain interpolant G(d; w) on 19 Chebyshev-spaced widths (~1.2 ms)
nKnots = 19;
thetaK = linspace(0,pi,nKnots);
wKnots = wMin+0.5*(wMax-wMin)*(1-cos(thetaK)).';
GKnots = zeros(numel(budget.dNodes),nKnots);
for ig = 1:nKnots
    GKnots(:,ig) = rd_spot_model(budget.dNodes,family,wKnots(ig),exponent0,budget);
end
ppG = pchip(wKnots.',GKnots);
evalG = @(w) max(0,ppval(ppG,w));

fminOpts = optimset('TolX',3e-4,'MaxFunEvals',18,'Display','off');
gridScores = zeros(nKnots,1);
for j = 1:np
    Pt = powerW(j);
    Rclosed = closedFormRadius(budget,metric,Pt);
    w0 = sqrt(max(wMin^2,Rclosed^2-budget.beamletRadiusM^2));
    w0 = min(wMax,max(wMin,w0));
    closedFormM(j) = w0;

    for ig = 1:nKnots
        gridScores(ig) = scalarObjective(GKnots(:,ig),Pt,budget,metric);
    end
    [~,bestIdx] = min(gridScores);
    lo = wKnots(max(1,bestIdx-2));
    hi = wKnots(min(nKnots,bestIdx+2));
    lo = min(lo,max(wMin,0.85*w0));
    hi = max(hi,min(wMax,1.20*w0));
    obj1D = @(w) scalarObjective(evalG(w),Pt,budget,metric);
    wBest = fminbnd(obj1D,lo,hi,fminOpts);
    kBest = exponent0;

    if optExp && strcmp(family,'robust')
        obj2D = @(uk) bounded2DRisk(uk,wMin,wMax,Pt,budget,metric);
        z0 = [logit((wBest-wMin)/max(wMax-wMin,1e-6)); logit((exponent0-1.25)/(2.6-1.25))];
        zOpt = fminsearch(obj2D,z0,optimset('TolX',2e-2,'TolFun',1e-5,'MaxFunEvals',35,'Display','off'));
        wBest = wMin+(wMax-wMin)*sigmoid(zOpt(1));
        kBest = 1.25+(2.6-1.25)*sigmoid(zOpt(2));
        Gbest = rd_spot_model(budget.dNodes,'robust',wBest,kBest,budget);
    else
        Gbest = evalG(wBest);
    end

    widthM(j) = wBest;
    exponentOut(j) = kBest;
    [predABER(j),predOP(j),predMeanPowerW(j)] = evalRisk(Gbest,Pt,budget);
end

sol = struct('family',family,'metric',metric,'powerW',powerW, ...
    'widthM',widthM,'closedFormWidthM',closedFormM,'exponent',exponentOut, ...
    'predictedABER',predABER,'predictedOP',predOP,'predictedMeanPowerW',predMeanPowerW);
end

function R = closedFormRadius(budget,metric,Pt)
sigma2 = budget.sigmaEffM^2;
denom = max(Pt*budget.eta*budget.kappaCos*budget.apertureRadiusM^2,realmin);
if strcmp(metric,'op')
    y = 2*sigma2*budget.kappaH*budget.Pth/denom;
else
    y = 4*sigma2*budget.kappaB*budget.Pth/denom;
end
if y>=1
    R = 0;
else
    R = sqrt(2*sigma2*log(1/y));
end
end

function val = bounded2DRisk(z,wMin,wMax,Pt,budget,metric)
w = wMin+(wMax-wMin)*sigmoid(z(1));
k = 1.25+(2.6-1.25)*sigmoid(z(2));
G = rd_spot_model(budget.dNodes,'robust',w,k,budget);
val = scalarObjective(G,Pt,budget,metric);
end

function val = scalarObjective(G,Pt,budget,metric)
[aber,op,mp] = evalRisk(G,Pt,budget);
switch metric
    case 'aber'
        val = aber-1e-12*mp;
    case 'op'
        val = op-1e-12*mp;
    otherwise
        val = -mp;
end
end

function [aber,op,meanP] = evalRisk(G,Pt,budget)
% Match RIS_phase/rp_link_metrics exactly: clamp log10(P_r) to the fading table
% domain [-13, 3] and interpolate with PCHIP (P_r == 0 -> BER = 0.5, OP = 1).
fading = budget.fading;
Pr = Pt*G;
if fading.deterministic
    R = budget.responsivityAW;
    noise = budget.noiseStdA;
    berSample = 0.5*erfc(R*Pr/(2*sqrt(2)*noise));
    cdfSample = double(Pr<fading.threshold);
else
    logPr = log10(max(Pr,realmin));
    logClamped = max(fading.logPower(1),min(fading.logPower(end),logPr));
    if isfield(fading,'berPP')
        berSample = ppval(fading.berPP,logClamped);
        cdfSample = ppval(fading.cdfPP,logClamped);
    else
        berSample = interp1(fading.logPower,fading.ber,logClamped,'pchip');
        cdfSample = interp1(fading.logPower,fading.cdf,logClamped,'pchip');
    end
    berSample(Pr<=0) = 0.5;
    cdfSample(Pr<=0) = 1.0;
    berSample = max(0,min(0.5,berSample));
    cdfSample = max(0,min(1,cdfSample));
end
inBer = sum(budget.dWeights.*berSample)+0.5*budget.dTailMass;
inOp = sum(budget.dWeights.*cdfSample)+1.0*budget.dTailMass;
inGain = sum(budget.dWeights.*G);
pF = budget.pF;
aber = 0.5*pF+(1-pF)*inBer;
op = pF+(1-pF)*inOp;
meanP = (1-pF)*Pt*inGain;
end

function z = logit(p)
p = min(1-1e-6,max(1e-6,p));
z = log(p/(1-p));
end

function p = sigmoid(z)
p = 1./(1+exp(-z));
end
