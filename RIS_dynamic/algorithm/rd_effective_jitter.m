function jit = rd_effective_jitter(c,gDesign,base,target,latency,poseCov,rateCov)
%RD_EFFECTIVE_JITTER Pose-to-spot Jacobian and effective receiver-plane jitter Sigma_eff.
%   jit = rd_effective_jitter(c,gDesign,base,target,latency,poseCov,rateCov)
%
%   Maps 6-DOF pose prediction residual covariance poseCov (for [dp; dalpha])
%   and in-window pose drift (T_u^2 / 12 * rateCov) onto the horizontal
%   receiver plane at gDesign.rxPlaneZ (Section 3.3 & thesis eq. c3_eff_jitter):
%     Sigma_eff = sigma_p^2 I_2 + J * poseCov * J' + (T_u^2 / 12) * J * rateCov * J'.
sigmaP = c.study.positionSigmaM;
baseCov = (sigmaP^2)*eye(2);
if nargin<6 || isempty(poseCov), poseCov = zeros(6,6); end
if nargin<7 || isempty(rateCov), rateCov = zeros(6,6); end

% Design nominal steering ramp on gDesign aimed at target
pSteer = rd_phase(c,gDesign,base,'steering',0,target);
bLoaded = pSteer.gradientOverK0;
ref = base.referenceXY;
weights = base.weights;

% Central finite-difference 2x6 Jacobian J = d(x_bar) / d([p_b; alpha_body])
steps = [1e-4 1e-4 1e-4 1e-4 1e-4 1e-4];
J = zeros(2,6);
for j = 1:6
    delta = zeros(6,1);
    delta(j) = steps(j);
    cPlus = spotCentroidUnderPosePerturbation(c,gDesign,ref,weights,bLoaded,delta);
    cMinus = spotCentroidUnderPosePerturbation(c,gDesign,ref,weights,bLoaded,-delta);
    J(:,j) = (cPlus-cMinus).'/(2*steps(j));
end

Tu = 0;
if ~isempty(latency) && isfield(latency,'updatePeriodS')
    Tu = latency.updatePeriodS;
end
covPred = J*poseCov*J.';
covDrift = (Tu^2/12)*(J*rateCov*J.');
covEff = 0.5*((baseCov+covPred+covDrift)+(baseCov+covPred+covDrift).');

eigEff = max(eig(covEff),0);
sigmaIsoM = sqrt(0.5*sum(eigEff));
sigmaPredM = sqrt(max(0,0.5*trace(covPred)));
sigmaDriftM = sqrt(max(0,0.5*trace(covDrift)));
svDeg = svd(J(:,4:6))*deg2rad(1);   % m per 1 deg attitude error

jit = struct('jacobian',J,'attitudeSensitivityCmPerDeg',100*svDeg(:).', ...
    'sigmaBaseM',sigmaP,'sigmaPredM',sigmaPredM,'sigmaDriftM',sigmaDriftM, ...
    'sigmaIsoM',sigmaIsoM,'covBase',baseCov,'covPred',covPred, ...
    'covDrift',covDrift,'covEff',covEff);
end

function xyBar = spotCentroidUnderPosePerturbation(c,g0,ref,weights,bLoaded,delta6)
% Hold TX beam and LC commands fixed while perturbing the RIS board by delta6.
g = g0;
g.pRis = g0.pRis+delta6(1:3);
g.RRis = g0.RRis*expSkew(delta6(4:6));
g.sourceLocal = g.RRis.'*(g.pTx-g.pRis);
g.directionLocal = g.RRis.'*g.dTx;
incoming = rp_layer_path(ref-g.sourceLocal(1:2).',[-g.sourceLocal(3),g.hIn], ...
    [c.optics.nWater,c.optics.nGlass],c.numerics.bisectionIterations);
q = incoming.q+bLoaded;
air2 = c.optics.nAir^2-sum(q.^2,2);
glass2 = c.optics.nGlass^2-sum(q.^2,2);
valid = air2>0 & glass2>0;
if ~any(valid)
    xyBar = g0.rxDesired(1:2).';
    return
end
qs = q(valid,:);
glass = sqrt(glass2(valid));
top = [ref(valid,:)+g.hOut*qs./glass,repmat(g.zTop,nnz(valid),1)];
world = top*g.RRis.'+g.pRis.';
direction = [qs,sqrt(air2(valid))]/c.optics.nAir*g.RRis.';
dist = (g.rxPlaneZ-world(:,3))./max(direction(:,3),realmin);
ok = direction(:,3)>c.numerics.forwardCosTolerance & dist>0;
if ~any(ok)
    xyBar = g0.rxDesired(1:2).';
    return
end
land = world(ok,1:2)+dist(ok).*direction(ok,1:2);
wOk = weights(valid);
wOk = wOk(ok);
xyBar = sum(land.*wOk,1)/max(sum(wOk),realmin);
end

function R = expSkew(v)
theta = norm(v);
if theta<1e-12
    R = eye(3)+[0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0];
    return
end
u = v/theta;
K = [0 -u(3) u(2);u(3) 0 -u(1);-u(2) u(1) 0];
R = eye(3)+sin(theta)*K+(1-cos(theta))*(K*K);
end
