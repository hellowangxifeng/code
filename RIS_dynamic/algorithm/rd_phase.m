function p = rd_phase(c,g,base,family,width,target,options)
%RD_PHASE Vectorized closed-form LC phase synthesis on the 99.9% spot-covered tiles.
%   p = rd_phase(c,g,base,family,width,target)
%   p = rd_phase(c,g,base,family,width,target,options)
%
%   base comes from RD_ACTIVE_TILES (only the K tiles covering 99.9% of the
%   incident spot). Every covered tile m receives the affine phase
%       phi_m(xi) = phi_0m + k0 b_m . (xi - r_m),   H_m = 0,
%   with b_m clamped and quantized to +-15.414 deg in 0.021 deg steps
%   (rp_command). Optional fields in options:
%     exponent     Weibull shape k of the 'robust' family (default c.study.robustExponent)
%     shapeMatrix  2x2 anisotropy matrix S with trace(S*S')/2 = 1 aligning the
%                  spot with an elliptical effective jitter Sigma_eff^(1/2)/sigma
%     centerShift  1x2 bias compensation added to target (default [0 0])
if nargin<7 || isempty(options), options = struct(); end
exponent = c.study.robustExponent;
if isfield(options,'exponent') && ~isempty(options.exponent)
    exponent = options.exponent;
end
shapeMatrix = eye(2);
if isfield(options,'shapeMatrix') && ~isempty(options.shapeMatrix)
    shapeMatrix = options.shapeMatrix;
end
centerShift = [0 0];
if isfield(options,'centerShift') && ~isempty(options.centerShift)
    centerShift = reshape(options.centerShift,1,2);
end

k0 = 2*pi/c.source.wavelength;
n = numel(base.unitIds);
ref = base.referenceXY;
weights = base.weights;
aim = reshape(target,1,2)+centerShift;

switch family
    case 'steering'
        centroid = sum(ref.*weights,1);
        incPath = rp_layer_path(centroid-g.sourceLocal(1:2).',[-g.sourceLocal(3),g.hIn], ...
            [c.optics.nWater,c.optics.nGlass],c.numerics.bisectionIterations);
        outgoing = rp_paraxial(c,g,centroid,aim);
        [b,command,saturated] = rp_command(c,outgoing.q-incPath.q);
        gradient = repmat(b,n,1);
        commandDeg = repmat(command,n,1);
        saturated = repmat(saturated,n,1);
        phase0 = mod(k0*(ref*b.'),2*pi);
        requested = repmat(aim,n,1);
    case {'flat_top','robust'}
        offsets = transportOffsets(ref,weights,family,width,exponent)*shapeMatrix.';
        requested = aim+offsets;
        wanted = rp_paraxial(c,g,ref,requested);
        [gradient,commandDeg,saturated] = rp_command(c,wanted.q-base.qInAtReference);
    otherwise
        error('rd:Family','Unknown RIS design family "%s".',family);
end

q = base.qInAtReference+gradient;
[actual,valid] = carrierLandingBatch(c,g,ref,q);
actual(~valid,:) = requested(~valid,:);
out = rp_paraxial(c,g,ref,actual);
out.valid = out.valid & valid;
if ~strcmp(family,'steering')
    if isfield(base,'incidentPhaseRad') && numel(base.incidentPhaseRad)==n
        incPhase = base.incidentPhaseRad;
    else
        input = rp_incident_field(c,g,ref);
        incPhase = input.phaseRad;
    end
    phase0 = mod(-incPhase-k0*out.opl,2*pi);
end

airKz = sqrt(max(0,c.optics.nAir^2-sum(q.^2,2)));
p = struct('unitIds',base.unitIds,'referenceXY',ref,'unitCenters',base.unitCenters, ...
    'qInAtReference',base.qInAtReference,'incomingH',base.incomingH, ...
    'gradientOverK0',gradient,'commandDeg',commandDeg, ...
    'phaseCurvature',zeros(2,2,n),'phaseAtReferenceRad',phase0, ...
    'targetsXY',actual,'requestedTargetsXY',requested,'outgoing',out, ...
    'phaseModel','linear','family',family,'targetWidthM',width, ...
    'robustExponent',exponent,'shapeMatrix',shapeMatrix, ...
    'targetCenterXY',aim,'saturated',saturated, ...
    'saturatedPowerFraction',sum(weights(saturated)), ...
    'coverageFraction',base.coverageFraction,'weights',weights, ...
    'unitDirectPowerW',base.unitDirectPowerW, ...
    'totalDirectPowerW',base.totalDirectPowerW, ...
    'evalPoseR',g.RRis,'evalPoseP',g.pRis, ...
    'referenceDirectionWorld',[q,airKz]/c.optics.nAir*g.RRis.', ...
    'objective',sprintf('%s design aimed at the common receiver',family));
end

function offset = transportOffsets(ref,weights,family,width,exponent)
meanXY = sum(ref.*weights,1);
D = ref-meanXY;
covariance = (D.*weights).'*D;
[V,L] = eig((covariance+covariance.')/2);
W = V*diag(1./sqrt(max(diag(L),1e-12)))*V.';
white = D*W;
radius = vecnorm(white,2,2);
[~,order] = sort(radius);
cumulative = cumsum(weights(order));
u = zeros(numel(weights),1);
u(order) = cumulative-weights(order)/2;
u = max(1e-7,min(1-1e-7,u));
azimuth = atan2(white(:,2),white(:,1));
if strcmp(family,'flat_top')
    radial = width*sqrt(u);
else
    radial = width*(-log1p(-u)).^(1/exponent)/sqrt(2*gamma(1+2/exponent));
end
offset = radial.*[cos(azimuth),sin(azimuth)];
end

function [xy,valid] = carrierLandingBatch(c,g,reference,q)
% Vectorized exact glass->air ray landing for N reference points simultaneously.
air2 = c.optics.nAir^2-sum(q.^2,2);
glass2 = c.optics.nGlass^2-sum(q.^2,2);
valid = air2>0 & glass2>0;
xy = nan(size(q));
if ~any(valid), return; end
ids = find(valid);
qs = q(ids,:);
glass = sqrt(glass2(ids));
top = [reference(ids,:)+g.hOut*qs./glass,repmat(g.zTop,numel(ids),1)];
world = top*g.RRis.'+g.pRis.';
direction = [qs,sqrt(air2(ids))]/c.optics.nAir*g.RRis.';
distance = (g.rxPlaneZ-world(:,3))./max(direction(:,3),realmin);
forward = direction(:,3)>c.numerics.forwardCosTolerance & distance>0;
landing = world+distance.*direction;
xy(ids(forward),:) = landing(forward,1:2);
valid(ids(~forward)) = false;
end
