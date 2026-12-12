function [pDesign, meta] = rn_baseline_ishida2025(c, gHold, allIds, allCenters, targetXY, Z, holdRmsAngleDeg)
%RN_BASELINE_ISHIDA2025 From-scratch implementation of Baseline 1:
%   T. Ishida, C. Ben Naila, and H. Okada, "Adaptive Beam Steering and Divergence
%   Control for Underwater Optical Wireless Communication Using Reinforcement
%   Learning," IEEE Photonics Journal, vol. 17, no. 3, Art. no. 7301410, June 2025.
%
%   Strictly follows Ishida et al. (2025) Eq.(3)-(4) and Section III-A/C with ZERO
%   reuse of RIS_dynamic's unique methods:
%     - Coarse discrete steering grid:     Delta_Omega = 1.0 deg (Sec. III-A)
%     - Coarse discrete divergence grid:   Delta_phi   = 0.5 deg (Sec. III-A)
%     - Objective: maximize top-hat conical SNR reward with -50 outage penalty (Eq. 3)
%     - Geometry:  thin-plane straight-line refraction (NO 1 cm glass Fermat inverse)
%     - Pose:      delayed zero-order hold gHold (NO causal SO(3) pose prediction)
%     - Tiles:     all 1600 array elements (NO 99.9% incident-spot active truncation)
%     - Phase:     incoherent beam divergence (NO Weibull k=1.6 OT / NO coherent phase)
n = numel(allIds);
srcLoc = gHold.sourceLocal(:).';
dstLoc = (gHold.RRis.'*([targetXY(:); Z] - gHold.pRis)).';
L = norm(dstLoc);

% Nominal thin-plane outgoing direction in board-local frame
uOutNom = dstLoc / max(L, realmin);

% 1. Coarse discrete beam steering quantized to 1.0 deg grid (Ishida Sec. III-A)
stepOm = c.ishida2025.steeringStepDeg;
thX = atand(uOutNom(1) / max(uOutNom(3), 1e-9));
thY = atand(uOutNom(2) / max(uOutNom(3), 1e-9));
thXq = round(thX / stepOm) * stepOm;
thYq = round(thY / stepOm) * stepOm;
uSteer = [tand(thXq), tand(thYq), 1.0];
uSteer = uSteer / norm(uSteer);
steerQuantErrDeg = acosd(min(1, max(-1, dot(uOutNom, uSteer))));

% 2. Expected angular displacement observed from wave motion (no RIS_dynamic jitter Jacobian)
%    Combines receiver hover sigma_pos with delayed board-tilt angular motion.
zDist = max(Z - gHold.pRis(3), 1e-3);
dispHoverDeg = atand(c.study.positionSigmaM / zDist);
% Snell refraction amplifies board tilt by ~ (n_water/n_air - 1) ~ 0.333 in air,
% plus direct reflection/transmission frame rotation (~1x): effective angular RMS ~ 1.33*rmsTilt
dispWaveDeg = (c.optics.nWater / c.optics.nAir) * holdRmsAngleDeg;
obsMotionDeg = hypot(dispHoverDeg, dispWaveDeg);
requiredHalfAngleDeg = steerQuantErrDeg + c.ishida2025.motionGuardSigma * obsMotionDeg;

% 3. Discrete conical divergence selection maximizing Ishida Eq.(3) SNR reward
%    h_a(phi) proportional to 1 / (1 - cos(phi)) if theta_0 <= phi, else outage (-50)
phiGrid = c.ishida2025.divergenceMinDeg : c.ishida2025.divergenceStepDeg : c.ishida2025.divergenceMaxDeg;
bestReward = -Inf;
phiBestDeg = phiGrid(end);
for phiDeg = phiGrid
    if requiredHalfAngleDeg <= phiDeg
        reward = 10*log10(1 / max(1 - cosd(phiDeg), 1e-12));
    else
        reward = c.ishida2025.outagePenalty;
    end
    if reward > bestReward
        bestReward = reward;
        phiBestDeg = phiDeg;
    end
end

% 4. Realize discrete steering + isotropic conical divergence on full 1600-tile thin plane
r3 = [allCenters, zeros(n,1)];
vIn = r3 - srcLoc;
uIn = vIn ./ vecnorm(vIn, 2, 2);
qInThin = c.optics.nWater * uIn(:,1:2);

rMax = max(vecnorm(allCenters, 2, 2));
radNorm = allCenters / max(rMax, 1e-9);
uOut = repmat(uSteer, n, 1);
uOut(:,1:2) = uOut(:,1:2) + tand(phiBestDeg) * radNorm;
uOut = uOut ./ vecnorm(uOut, 2, 2);
qOutThin = c.optics.nAir * uOut(:,1:2);

% Physical LC hardware clamping & quantization when loaded onto the real board
[grad, cmdDeg, sat] = rp_command(c, qOutThin - qInThin);

pDesign = struct( ...
    'unitIds', allIds(:), ...
    'referenceXY', allCenters, ...
    'unitCenters', allCenters, ...
    'qInAtReference', zeros(n,2), ...
    'incomingH', zeros(2,2,n), ...
    'gradientOverK0', grad, ...
    'commandDeg', cmdDeg, ...
    'phaseCurvature', zeros(2,2,n), ...
    'phaseAtReferenceRad', zeros(n,1), ...
    'targetsXY', repmat(reshape(targetXY,1,2), n, 1), ...
    'outgoing', struct('valid', true(n,1)), ...
    'phaseModel', 'linear', ...
    'evalPoseR', gHold.RRis, ...
    'evalPoseP', gHold.pRis);

meta = struct( ...
    'paper', 'Ishida et al., IEEE Photonics Journal 2025', ...
    'steerAngleDeg', [thXq, thYq], ...
    'steerQuantErrDeg', steerQuantErrDeg, ...
    'divergenceHalfAngleDeg', phiBestDeg, ...
    'saturatedFraction', mean(sat));
end
