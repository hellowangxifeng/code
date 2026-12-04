function [p,info] = rd_design_direct(c,g,base,target,rx,family,metric,powerW,options)
%RD_DESIGN_DIRECT Direct closed-form + 1D/2D optimal RIS phase synthesis (Route A).
%   [p,info] = rd_design_direct(c,g,base,target,rx,family,metric,powerW,options)
%
%   Chains Sections 1.2-1.5 in milliseconds without enumerating candidate grids:
%     1. rd_link_budget: eta, kappa_cos, R_b(L), [w_min, w_max], Sigma_eff, fading
%     2. rd_optimal_width: closed-form initial R* + 1D/2D lookup-table refinement
%     3. rd_phase: 99.9%-covered tiles -> whitened quantiles -> elliptical
%        anisotropy shaping -> layered Fermat inverse -> 0.021 deg LC quantisation
%     4. (Optional offline calibration, options.calibrateField = true): one
%        rd_wave check + 1-step secant width correction w_req <- w_req * R_model / R_real.
if nargin<9 || isempty(options), options = struct(); end
clock = tic;

jitterCov = [];
if isfield(options,'jitterCov'), jitterCov = options.jitterCov; end
ocean = c.study.turbulence;
if isfield(options,'ocean') && ~isempty(options.ocean), ocean = options.ocean; end
atmosphere = c.study.atmosphere;
if isfield(options,'atmosphere') && ~isempty(options.atmosphere)
    atmosphere = options.atmosphere;
end
centerShift = [0 0];
if isfield(options,'centerShift') && ~isempty(options.centerShift)
    centerShift = options.centerShift;
end

budget = rd_link_budget(c,g,base,target,rx,jitterCov,ocean,atmosphere);
sol = rd_optimal_width(c,budget,family,metric,powerW,options);

phaseOpts = struct('exponent',sol.exponent(1),'shapeMatrix',budget.jitterShape, ...
    'centerShift',centerShift);
p = rd_phase(c,g,base,family,sol.widthM(1),target,phaseOpts);
elapsedDirect = toc(clock);

info = struct('budget',budget,'solution',sol, ...
    'requestedWidthM',sol.widthM(1),'closedFormWidthM',sol.closedFormWidthM(1), ...
    'robustExponent',sol.exponent(1),'predictedABER',sol.predictedABER(1), ...
    'predictedOP',sol.predictedOP(1),'predictedMeanPowerW',sol.predictedMeanPowerW(1), ...
    'activeTiles',base.tileCount,'coverageFraction',base.coverageFraction, ...
    'saturatedPowerFraction',p.saturatedPowerFraction, ...
    'elapsedDirectSeconds',elapsedDirect,'calibrated',false,'calibrationFactor',1);

if isfield(options,'calibrateField') && options.calibrateField && ...
        isfield(options,'scene') && ~strcmp(family,'steering') && ~strcmp(metric,'mean_power')
    s = options.scene;
    [wReal,rReal] = quickBallisticSpotRadius(c,s,g,target,p);
    rTarget = hypot(sol.widthM(1),budget.beamletRadiusM);
    if rReal>1e-4 && isfinite(rReal)
        factor = max(0.7,min(1.4,rTarget/rReal));
        wCal = min(budget.widthBounds(2),max(budget.widthBounds(1),sol.widthM(1)*factor));
        p = rd_phase(c,g,base,family,wCal,target,phaseOpts);
        info.calibrated = true;
        info.calibrationFactor = factor;
        info.uncalibratedBallisticRadiusM = rReal;
        info.calibratedWidthM = wCal;
        info.calibrationWave = wReal;
    end
end
end

function [w,rBallistic] = quickBallisticSpotRadius(c,s,gEval,target,pDesign)
% Evaluate ballistic spot second-moment radius (excluding scattered halo) for secant step.
[pEval,rWave] = rd_apply_program(c,gEval,s.a,[],pDesign,s.trueBase);
native = rp_receiver_window(c,gEval,s.a,pEval,rWave);
half = max(c.wave.receiverHalfWidthM,abs(native.centerXY-target)+native.halfWidthM);
pixel = c.rx.apertureRadius/c.wave.pixelsPerRadius;
bins = min(c.wave.maxBins,max(c.wave.minBins,ceil(2*half/pixel)));
cw = c;
cw.spot.mapBins = bins;
pEval.centerXY = target;
pEval.receiverHalfWidthM = half;
w = rd_wave(cw,gEval,s.a,s.mc,pEval,rWave);
% Measure pure ballistic spot radius so scattered background halo does not bias secant step
wBal = w;
wBal.irradianceWm2 = w.ballisticPixelMeanWm2;
statsBal = rp_spot_stats(wBal);
rBallistic = statsBal.equivalentRadiusM;
end
