function q = rd_condition(c,s,z)
%RD_CONDITION Direct optimal RIS synthesis + rough-sea comparison at height z.
%   1. Common physical RX on Z = Zc + z inside the 99.9%-covered reachable cone.
%   2. Effective jitter Sigma_eff(z) from pose-prediction residuals + window drift.
%   3. Direct optimal widths w*(P_t) solved analytically + 1D/2D lookup refinement
%      from SNR/link-budget pre-parameters (no fixed 19-width grid enumeration),
%      deduplicated within c.design.mergeToleranceM for complex-field evaluation.
Z = s.Zc+z;
gTrue = s.g;
gTrue.rxPlaneZ = Z;
gDesign = s.gDesign;
gDesign.rxPlaneZ = Z;
placement = s.placement;
placement.rxPlaneZ = Z;

[target,ok] = rp_carrier_landing(c,placement,[0 0],s.q0);
assert(ok,'rd:Receiver','The receiver direction misses the plane z = %g m.',z);
gTrue.rxDesired = [target(:);Z];
gDesign.rxDesired = [target(:);Z];

samples = rp_link_samples(c);
origin = [gTrue.pRis(1:2).',gTrue.pRis(3)+c.ris.thickness];
rx = rd_receiver(c,origin,target,Z,samples);

innovCov = [];
if isfield(c,'delay') && isfield(c.delay,'useSafetyValve') && c.delay.useSafetyValve && ...
        isfield(s.predStats,'recentInnovCov')
    innovCov = s.predStats.recentInnovCov;
end
jit = rd_delay('jitter',c,gDesign,s.designBase,target,z,s.latency, ...
    s.predStats.poseCov,s.predStats.rateCov,innovCov);
fprintf(['[condition] U = %g m/s, z = %g m: RX (%.2f, %.2f, %.2f) m, ' ...
    'sigma_eff = %.2f cm (base %.1f + pred %.2f + drift %.2f + valve %.2f cm)\n'], ...
    s.wind,z,target(1),target(2),Z,100*jit.sigmaIsoM, ...
    100*jit.sigmaBaseM,100*jit.sigmaPredM,100*jit.sigmaDriftM,100*jit.sigmaValveM);

land = rd_to_plane(s.air,Z);
edges = @(x0) x0+linspace(-c.maps.halfWidthM,c.maps.halfWidthM,c.maps.bins+1);
direct = struct('gain',single(rd_capture(c,rd_compress(land,c.compress),rx)), ...
    'map',single(rd_map(land,edges(target(1)),edges(target(2)))), ...
    'mapHalfWidthM',c.maps.halfWidthM,'planePowerW',sum(land.power), ...
    'planeBallisticPowerW',sum(land.power(land.ballistic)),'ledger',s.directLedger);
fprintf('    direct   mean gain %.4g (plane power %.4g W)\n',mean(direct.gain),direct.planePowerW);

[specs,directPlan] = buildDirectSpecs(c,gDesign,s.designBase,target,rx,jit);
fprintf('    direct optimal synthesis -> %d unique RIS programs (vs 19 in legacy grid)\n',numel(specs));

fieldHash = rd_code_hash('field');
physical = rmfield(rd_physical(c),'direct');
folder = fullfile(c.cache.folder,'designs');
if ~isfolder(folder), mkdir(folder); end
nSpecs = numel(specs);
designFiles = cell(1,nSpecs);
for j = 1:nSpecs
    designFiles{j} = fullfile(folder,sprintf('design_U%g_z%g_%s_w%04d_k%03d.mat',s.wind,z, ...
        specs(j).family,round(10000*specs(j).width),round(100*specs(j).exponent)));
end
% Strip unused direct-link photons (s.air) before broadcasting scene data to parfor workers
sWorker = struct('designBase',s.designBase,'trueBase',s.trueBase,'a',s.a,'lcp',s.lcp,'mc',s.mc);
wind = s.wind;
E = cell(1,nSpecs);
if c.run.parallel && ~isempty(ver('parallel'))
    parfor j = 1:nSpecs
        E{j} = evalOneSpec(c,sWorker,gTrue,gDesign,target,specs(j),samples,rx,jit, ...
            designFiles{j},physical,fieldHash,wind,z);
    end
else
    for j = 1:nSpecs
        E{j} = evalOneSpec(c,sWorker,gTrue,gDesign,target,specs(j),samples,rx,jit, ...
            designFiles{j},physical,fieldHash,wind,z);
    end
end

q = struct('distanceM',z,'wind',s.wind,'Z',Z,'targetXY',target,'rxOrigin',origin, ...
    'rxRay',rx.ray,'psi',single(rx.psi),'fovOutageExact',rx.fovOutageExact, ...
    'pose',s.pose,'q0',s.q0,'jitter',jit,'directPlan',directPlan, ...
    'direct',direct,'candidates',[E{:}]);
end

function e = evalOneSpec(c,sWorker,gTrue,gDesign,target,spec,samples,rx,jit,file,physical,fieldHash,wind,z)
fp = struct('physical',physical,'wind',wind,'z',z,'spec',spec,'code',fieldHash);
e = rd_cached(file,fp,@() rd_candidate(c,sWorker,gTrue,gDesign,target,spec,samples,rx,jit),c.run.resume);
end

function [specs,plan] = buildDirectSpecs(c,gDesign,base,target,rx,jit)
% Compute optimal widths directly from pre-parameters across operating SNR anchors
% and turbulence channels, then merge close widths within c.design.mergeToleranceM.
anchorPw = 10.^(c.design.anchorPowersDBm(:)/10)/1000;
T = c.metrics.turbulence;
nt = size(T,1);

specs = struct('family','steering','width',0,'exponent',c.study.robustExponent, ...
    'shapeMatrix',eye(2));

budgets = cell(nt,1);
for t = 1:nt
    budgets{t} = rd_link_budget(c,gDesign,base,target,rx,jit.covEff,T{t,1},T{t,2});
end
shapeMat = budgets{1}.jitterShape;

for famCell = c.design.families
    fam = famCell{1};
    rawWidths = budgets{1}.widthBounds(1);     % always include focusing limit for Max mean power
    rawExponents = c.study.robustExponent;
    for t = 1:nt
        solA = rd_optimal_width(c,budgets{t},fam,'aber',anchorPw);
        solO = rd_optimal_width(c,budgets{t},fam,'op',anchorPw);
        rawWidths = [rawWidths;solA.widthM(:);solO.widthM(:)]; %#ok<AGROW>
        rawExponents = [rawExponents;solA.exponent(:);solO.exponent(:)]; %#ok<AGROW>
    end
    [mergedW,mergedK] = mergeWidths(rawWidths,rawExponents,c.design.mergeToleranceM);
    for m = 1:numel(mergedW)
        specs(end+1) = struct('family',fam,'width',mergedW(m), ...
            'exponent',mergedK(m),'shapeMatrix',shapeMat); %#ok<AGROW>
    end
end

% Precompute continuous direct width trajectories w*(P_t) on the full power grid
PwGrid = 10.^(c.metrics.powerDBm(:)/10)/1000;
trajectories = cell(1,nt);
for t = 1:nt
    b = budgets{t};
    fAber = rd_optimal_width(c,b,'flat_top','aber',PwGrid);
    fOp   = rd_optimal_width(c,b,'flat_top','op',PwGrid);
    rAber = rd_optimal_width(c,b,'robust','aber',PwGrid);
    rOp   = rd_optimal_width(c,b,'robust','op',PwGrid);
    trajectories{t} = struct('flatABER',single(fAber.widthM), ...
        'flatOP',single(fOp.widthM),'robustABER',single(rAber.widthM), ...
        'robustOP',single(rOp.widthM),'focusWidthM',b.widthBounds(1), ...
        'maxReachableWidthM',b.widthBounds(2),'beamletRadiusM',b.beamletRadiusM, ...
        'eta',b.eta,'sigmaEffM',b.sigmaEffM);
end
plan = struct('anchorPowersDBm',c.design.anchorPowersDBm, ...
    'mergeToleranceM',c.design.mergeToleranceM,'trajectories',{trajectories});
end

function [wOut,kOut] = mergeWidths(wIn,kIn,tol)
% Drift-free complete-linkage medoid clustering:
%   1. The focusing anchor wSorted(1) (= w_min) is always preserved verbatim.
%   2. Each subsequent cluster collects points within <= 2*tol of its start
%      and picks the exact medoid wSorted(iMed), so every wOut is an exact
%      solved optimal width and every input lies within <= tol of its medoid.
[wSorted,ord] = sort(wIn(:));
kSorted = kIn(ord);
keep = [true; diff(wSorted)>1e-7];
wSorted = wSorted(keep);
kSorted = kSorted(keep);

wOut = wSorted(1);
kOut = kSorted(1);
idx = find(wSorted>wSorted(1)+tol,1,'first');
while ~isempty(idx) && idx<=numel(wSorted)
    iEnd = find(wSorted<=wSorted(idx)+2*tol,1,'last');
    iMed = round(0.5*(idx+iEnd));
    wOut(end+1,1) = wSorted(iMed); %#ok<AGROW>
    kOut(end+1,1) = kSorted(iMed); %#ok<AGROW>
    idx = iEnd+1;
end
end
