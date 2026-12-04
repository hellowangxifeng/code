function base = rd_active_tiles(c,g,a)
%RD_ACTIVE_TILES Select RIS tiles covering c.array.spotCoverage (99.9%) of the incident spot.
%   base = rd_active_tiles(c,g)     fast analytical BSF footprint (no MC needed)
%   base = rd_active_tiles(c,g,a)   uses deterministic tile powers from rp_illuminate
%
%   Instead of running layered Fermat bisection and phase synthesis on all
%   40x40 = 1600 tiles (most of which sit outside the ~10x13 cm underwater
%   laser footprint), only the minimal tile subset carrying the top
%   coverageFraction (default 0.999 = 99.9%) of ballistic power is retained.
coverage = 0.999;
if isfield(c.array,'spotCoverage') && ~isempty(c.array.spotCoverage)
    coverage = c.array.spotCoverage;
end
count = c.array.count;
pitch = c.array.pitchM;
[ux,uy] = meshgrid(((1:count(1))-(count(1)+1)/2)*pitch(1), ...
    ((1:count(2))-(count(2)+1)/2)*pitch(2));
centers = [reshape(ux.',[],1),reshape(uy.',[],1)];

if nargin>=3 && ~isempty(a) && isfield(a,'unitDirectPowerW')
    tilePower = a.unitDirectPowerW(:);
    refAll = a.referenceXY;
else
    [tilePower,refAll] = analyticalSpotTiles(c,g,centers);
end

positive = find(tilePower>0);
assert(~isempty(positive),'rd:NoIllumination','The incident beam misses all RIS tiles.');
[sortedP,ord] = sort(tilePower(positive),'descend');
totalP = sum(sortedP);
cumP = cumsum(sortedP);
k = find(cumP>=coverage*totalP-1e-15,1,'first');
if isempty(k), k = numel(sortedP); end
ids = sort(positive(ord(1:k)));
n = numel(ids);

ref = refAll(ids,:);
unitP = tilePower(ids);
weights = unitP/max(sum(unitP),realmin);
incoming = rp_layer_path(ref-g.sourceLocal(1:2).',[-g.sourceLocal(3),g.hIn], ...
    [c.optics.nWater,c.optics.nGlass],c.numerics.bisectionIterations);
q = reshape(incoming.q.',2,1,n);
identity = repmat(eye(2),1,1,n);
kw = incoming.kz(:,1);
kg = incoming.kz(:,2);
J = identity.*reshape(-g.sourceLocal(3)./kw+g.hIn./kg,1,1,n)+ ...
    pagemtimes(q,pagetranspose(q)).*reshape(-g.sourceLocal(3)./kw.^3+g.hIn./kg.^3,1,1,n);
incomingH = pagemldivide(J,identity);

% Exact Gaussian wavefront phase at reference points (identical to rp_incident_field)
k0 = 2*pi/c.source.wavelength;
bottomRef = ref-g.hIn*incoming.q./kg;
deltaRef = [bottomRef,zeros(n,1)]-g.sourceLocal.';
axialRef = deltaRef*g.directionLocal;
radialSq = max(0,sum(deltaRef.^2,2)-axialRef.^2);
zR = pi*c.optics.nWater*c.source.waist^2/c.source.wavelength;
waterOpl = c.optics.nWater*(axialRef+0.5*radialSq.*(axialRef./(axialRef.^2+zR^2)));
incidentPhaseRad = k0*(waterOpl+c.optics.nGlass*incoming.length(:,2))-atan2(axialRef,zR);

base = struct('unitIds',ids,'referenceXY',ref,'unitCenters',centers(ids,:), ...
    'allCenters',centers,'qInAtReference',incoming.q,'incomingOpl',incoming.opl, ...
    'incomingH',incomingH,'incidentPhaseRad',incidentPhaseRad, ...
    'unitDirectPowerW',unitP,'weights',weights, ...
    'totalDirectPowerW',totalP,'coveredDirectPowerW',sum(unitP), ...
    'coverageFraction',sum(unitP)/max(totalP,realmin),'spotCoverageTarget',coverage, ...
    'tileCount',n,'totalTiles',prod(count));
end

function [tilePower,reference] = analyticalSpotTiles(c,g,centers)
% Closed-form water->glass Snell projection + Gaussian BSF density (microseconds).
nw = c.optics.nWater;
ng = c.optics.nGlass;
depth = -g.sourceLocal(3);
sourceRot = g.RRis.'*g.RTx;
axisNormal = sourceRot.'*[0;0;1];

% Exact 2-step Newton refinement for the lower-face entry point of each tile centre
qAxis = nw*g.directionLocal(1:2).';
if norm(qAxis)>=ng, qAxis = (ng*0.99/norm(qAxis))*qAxis; end
bottom = centers-g.hIn*qAxis/sqrt(max(ng^2-sum(qAxis.^2),realmin));
for it = 1:2
    dw = bottom-g.sourceLocal(1:2).';
    lw = sqrt(sum(dw.^2,2)+depth^2);
    qw = nw*dw./lw;
    kg = sqrt(max(ng^2-sum(qw.^2,2),1e-12));
    res = bottom+g.hIn*qw./kg-centers;
    % Diagonal slope d(res)/d(bottom) ~ 1 + (hIn*nw)/(lw*kg)
    stepScale = 1+(g.hIn*nw)./(lw.*kg);
    bottom = bottom-res./stepScale;
end
dw = bottom-g.sourceLocal(1:2).';
lw = sqrt(sum(dw.^2,2)+depth^2);
q = nw*dw./lw;
kw = nw*depth./lw;
kg = sqrt(max(ng^2-sum(q.^2,2),1e-12));

r = ([bottom,zeros(size(centers,1),1)]-g.sourceLocal.')*sourceRot;
z = r(:,3);
ell = vecnorm(r,2,2);
good = z>0 & ell<=c.mc.maxPath & all(abs(bottom)<=[c.ris.Lx c.ris.Ly]/2,2) & sum(q.^2,2)<ng^2;

tilePower = zeros(size(centers,1),1);
reference = centers;
if ~any(good), return; end

div2 = c.source.divergence^2;
ext = c.water.absorption+c.water.scattering;
rg = r(good,:);
zg = z(good);
qg = q(good,:);
q2 = sum(qg.^2,2);
kwg = kw(good);
kgg = kg(good);
detWater = (depth./kwg).^2.*(1+q2./kwg.^2);
aa = depth./kwg+g.hIn./kgg;
bb = depth./kwg.^3+g.hIn./kgg.^3;
jacobian = detWater./(aa.*(aa+bb.*q2));
density = 2/(pi*div2)*exp(-2*sum(rg(:,1:2).^2,2)./(div2*zg.^2)-ext*ell(good)).* ...
    max(rg*axisNormal,0)./zg.^3.*jacobian.*rp_fresnel(nw,ng,qg);
tilePower(good) = c.source.power*prod(c.array.apertureM)*density;

% First-order within-aperture log-intensity slope shift for the tile power centroid
gradR = [-4*rg(:,1)./(div2*zg.^2),-4*rg(:,2)./(div2*zg.^2), ...
    4*sum(rg(:,1:2).^2,2)./(div2*zg.^3)-3./zg-ext*rg(:,3)./max(ell(good),realmin)];
gradLocal = gradR*sourceRot(1:2,:).';
shift = gradLocal.*(c.array.apertureM.^2/12);
maxShift = 0.45*c.array.apertureM;
shift = max(-maxShift,min(maxShift,shift));
bright = false(size(centers,1),1);
bright(good) = tilePower(good)>max(tilePower(good))*1e-10;
reference(bright,:) = centers(bright,:)+shift(bright(good),:);
end
