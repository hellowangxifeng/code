function [pEval,rWave,pkMC] = rd_apply_program(c,gTrue,aTrue,lcpTrue,pDesign,trueBase)
%RD_APPLY_PROGRAM Load a synthesized LC command onto the true evaluation pose and trace packets.
%   [pEval,rWave,pkMC] = rd_apply_program(c,gTrue,aTrue,lcpTrue,pDesign,trueBase)
%
%   1. Pose transfer (Requirement 3): pDesign holds the hardware commands
%      (unitIds, commandDeg, gradientOverK0, phaseAtReferenceRad) computed on
%      the predicted pose gDesign. At optical arrival time the board is at
%      gTrue: the programmed tiles keep their board-local LC commands while
%      receiving gTrue's incident wavevectors and outgoing geometry.
%   2. Idle outer tiles (99.9% coverage truncation): tiles outside
%      pDesign.unitIds are unprogrammed (zero phase gradient). Scattered and
%      residual 0.1% packets hitting outer tiles refract passively with b = 0,
%      avoiding 1600-tile index assumptions in rp_trace while preserving full
%      physical energy accounting between complex field and MC.
pEval = pDesign;
samePose = nargin<6 || isempty(trueBase) || ...
    (isequal(pDesign.unitIds,trueBase.unitIds) && ...
    max(abs(pDesign.qInAtReference-trueBase.qInAtReference),[],'all')<1e-13 && ...
    isfield(pDesign,'evalPoseR') && max(abs(pDesign.evalPoseR-gTrue.RRis),[],'all')<1e-13);

if ~samePose
    ids = pDesign.unitIds;
    ref = aTrue.referenceXY(ids,:);
    incoming = rp_layer_path(ref-gTrue.sourceLocal(1:2).',[-gTrue.sourceLocal(3),gTrue.hIn], ...
        [c.optics.nWater,c.optics.nGlass],c.numerics.bisectionIterations);
    n = numel(ids);
    q3 = reshape(incoming.q.',2,1,n);
    identity = repmat(eye(2),1,1,n);
    kw = incoming.kz(:,1);
    kg = incoming.kz(:,2);
    J = identity.*reshape(-gTrue.sourceLocal(3)./kw+gTrue.hIn./kg,1,1,n)+ ...
        pagemtimes(q3,pagetranspose(q3)).*reshape(-gTrue.sourceLocal(3)./kw.^3+gTrue.hIn./kg.^3,1,1,n);
    k0 = 2*pi/c.source.wavelength;
    % Keep physical board-local phase phi_0 + k0 b . (xi - ref) invariant under reference shift!
    pEval.phaseAtReferenceRad = mod(pDesign.phaseAtReferenceRad+ ...
        k0*sum(pEval.gradientOverK0.*(ref-pDesign.referenceXY),2),2*pi);
    pEval.referenceXY = ref;
    pEval.unitCenters = aTrue.unitCenters(ids,:);
    pEval.qInAtReference = incoming.q;
    pEval.incomingH = pagemldivide(J,identity);
    qOut = incoming.q+pEval.gradientOverK0;
    [actual,valid] = landingBatch(c,gTrue,ref,qOut);
    fallback = pEval.targetsXY;
    actual(~valid,:) = fallback(~valid,:);
    out = rp_paraxial(c,gTrue,ref,actual);
    out.valid = out.valid & valid;
    pEval.targetsXY = actual;
    pEval.outgoing = out;
    pEval.unitDirectPowerW = aTrue.unitDirectPowerW(ids);
    airKz = sqrt(max(0,c.optics.nAir^2-sum(qOut.^2,2)));
    pEval.referenceDirectionWorld = [qOut,airKz]/c.optics.nAir*gTrue.RRis.';
end

if nargout<2, return; end
totalTiles = prod(c.array.count);
gradFull = zeros(totalTiles,2);
gradFull(pEval.unitIds,:) = pEval.gradientOverK0;
rWave = traceBoardPackets(c,gTrue,aTrue.lcXY,aTrue.qIn,aTrue.powerW,aTrue.unitId,gradFull);

if nargout<3, return; end
if isempty(lcpTrue)
    pkMC = struct('xy',zeros(0,2),'dir',zeros(0,3),'power',zeros(0,1),'ballistic',false(0,1));
    return
end
rMC = traceBoardPackets(c,gTrue,lcpTrue.lcXY,lcpTrue.qIn,lcpTrue.powerW,lcpTrue.unitId,gradFull);
ok = rMC.valid & rMC.powerW>0;
pkMC = struct('xy',rMC.landing(ok,1:2),'dir',rMC.directionWorld(ok,:), ...
    'power',rMC.powerW(ok),'ballistic',lcpTrue.ballistic(ok));
end

function r = traceBoardPackets(c,g,lcXY,qIn,powerW,unitId,gradFull)
gradient = gradFull(unitId,:);
q = qIn+gradient;
glass2 = c.optics.nGlass^2-sum(q.^2,2);
glassKz = sqrt(max(glass2,realmin));
topXY = lcXY+g.hOut*q./glassKz;
inside = abs(topXY(:,1))<=c.ris.Lx/2 & abs(topXY(:,2))<=c.ris.Ly/2;
topWorld = [topXY,repmat(g.zTop,size(q,1),1)]*g.RRis.'+g.pRis.';
air2 = c.optics.nAir^2-sum(q.^2,2);
direction = [q,sqrt(max(0,air2))]/c.optics.nAir*g.RRis.';
up = direction(:,3)>c.numerics.forwardCosTolerance;
distance = (g.rxPlaneZ-topWorld(:,3))./max(direction(:,3),realmin);
valid = glass2>0 & air2>0 & inside & up & distance>0;
landing = topWorld+distance.*direction;
landing(~valid,:) = NaN;
status = ones(size(valid),'uint8');
status(glass2>0 & air2>0 & inside & (~up | distance<=0)) = 2;
status(~inside) = 3;
status(valid) = 0;
r = struct('qOut',q,'loadedGradientOverK0',gradient,'topXY',topXY,'topWorld',topWorld, ...
    'directionWorld',direction,'landing',landing,'valid',valid,'status',status, ...
    'powerW',powerW.*rp_fresnel(c.optics.nGlass,c.optics.nAir,q), ...
    'inputPowerW',powerW,'unitId',unitId);
end

function [xy,valid] = landingBatch(c,g,reference,q)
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
