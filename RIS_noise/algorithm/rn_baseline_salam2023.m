function [pDesign, meta] = rn_baseline_salam2023(c, gHold, allIds, allCenters, targetXY, Z)
%RN_BASELINE_SALAM2023 From-scratch implementation of Baseline 2:
%   R. Salam, A. Srivastava, V. A. Bohara, and A. Ashok, "An Optical Intelligent
%   Reflecting Surface-Assisted Underwater Wireless Communication System," IEEE
%   Open Journal of the Communications Society (OJCOMS), vol. 4, pp. 1774-1786,
%   Aug. 2023 (DOI: 10.1109/OJCOMS.2023.3303190).
%
%   Strictly follows Salam et al. (2023) Section II, Eq.(6)-(9) with ZERO reuse
%   of RIS_dynamic's unique methods:
%     - Per-element geometric-optics aiming: each tile (k,l) at centroid R_{k,l}
%       independently redirects the straight-line ray S -> R_{k,l} -> D (exact
%       transmissive Snell counterpart of Salam Eq. 7 mirror orientation N_{k,l})
%     - Geometry:  thin-plane straight-line optics (NO 1 cm glass Fermat inverse)
%     - Phase:     incoherent mirror array, phi_{0m} = 0 (p. 1778: "optical signal
%                  is not altered in terms of phase, amplitude, or other properties")
%     - Pose:      delayed zero-order hold gHold (NO causal SO(3) pose prediction)
%     - Tiles:     all 1600 array elements (NO 99.9% active tile truncation)
%     - Beamwidth: NO spot broadening or jitter-aware ABER/OP optimization
n = numel(allIds);
srcLoc = gHold.sourceLocal(:).';
dstLoc = (gHold.RRis.'*([targetXY(:); Z] - gHold.pRis)).';

% Straight-line incident and outgoing unit vectors per element (thin interface z = 0)
r3 = [allCenters, zeros(n,1)];
vIn  = r3 - srcLoc;
uIn  = vIn  ./ vecnorm(vIn, 2, 2);
vOut = dstLoc - r3;
uOut = vOut ./ vecnorm(vOut, 2, 2);

% Thin-interface Snell deflection gradient (transmissive counterpart of Eq. 7)
qInThin  = c.optics.nWater * uIn(:,1:2);
qOutThin = c.optics.nAir   * uOut(:,1:2);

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
    'paper', 'Salam et al., IEEE OJCOMS 2023', ...
    'mode', 'Per-element geometric-optics aiming (Eq. 6-9, incoherent)', ...
    'saturatedFraction', mean(sat));
end
