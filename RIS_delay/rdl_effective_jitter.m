function s = rdl_effective_jitter(c,J,poseCov,rateCov,holdS,innovCov)
%RDL_EFFECTIVE_JITTER Receiver jitter seen by the phase design after prediction.
%   s = rdl_effective_jitter(c,J,poseCov)                       prediction residual only
%   s = rdl_effective_jitter(c,J,poseCov,rateCov,holdS)         + drift in the LC window
%   s = rdl_effective_jitter(c,J,poseCov,rateCov,holdS,innovCov)+ online innovation safety valve
%   J        2x6 spot Jacobian (rdl_jacobian)
%   poseCov  6x6 second moment of the prediction error (rdl_backtest .cov)
%   rateCov  6x6 covariance of the pose rate (rdl_backtest .rateCov)
%   holdS    length of the window in which one LC program is active (s);
%            the program is designed for the window centre, so the pose
%            drift contributes T_u^2/12 times the rate covariance.
%   innovCov optional 6x6 recent causal innovation second moment (or struct
%            with fields .cov, .gateRatio, .gain). When the recent spot
%            innovation trace exceeds gateRatio * trace(J*poseCov*J'), a PSD
%            excess covariance is added to temporarily broaden the robust
%            beam width during rogue-wave transients.
%       Sigma_eff = sigma_p^2 I + J poseCov J^T + (T_u^2/12) J rateCov J^T + S_valve
%   s.cov (2x2), s.sigmaIsoM = sqrt(trace/2), s.sigmaMaxM, s.parts (m^2),
%   s.valve (active flag, ratio, inflationFactor).
sp = c.geometry.positionSigmaM;
prediction = J*poseCov*J.';
drift = zeros(2);
if nargin>=5 && ~isempty(rateCov)
    drift = J*rateCov*J.'*holdS^2/12;
end

valveCov = zeros(2);
valveInfo = struct('active',false,'ratio',0,'inflationFactor',1.0,'traceM2',0);
if nargin>=6 && ~isempty(innovCov)
    gateRatio = 1.5;
    gain = 1.0;
    if isfield(c,'safetyValve')
        if isfield(c.safetyValve,'gateRatio'), gateRatio = c.safetyValve.gateRatio; end
        if isfield(c.safetyValve,'gain'), gain = c.safetyValve.gain; end
    end
    if isstruct(innovCov)
        if isfield(innovCov,'gateRatio'), gateRatio = innovCov.gateRatio; end
        if isfield(innovCov,'gain'), gain = innovCov.gain; end
        iCov6 = innovCov.cov;
    else
        iCov6 = innovCov;
    end
    S_innov = J*iCov6*J.';
    S_innov = 0.5*(S_innov+S_innov.');
    trBase = max(trace(prediction),1e-12);
    trInnov = max(trace(S_innov),0);
    ratio = trInnov/trBase;
    valveInfo.ratio = ratio;
    if ratio>gateRatio && trInnov>0
        weight = gain*max(0,1-gateRatio/ratio);
        valveCov = weight*S_innov;
        valveInfo.active = true;
        valveInfo.traceM2 = trace(valveCov);
        valveInfo.inflationFactor = sqrt(max(1,(trace(prediction)+trace(valveCov))/trBase));
    end
end

S = sp^2*eye(2)+prediction+drift+valveCov;
S = (S+S.')/2;
s = struct('cov',S,'sigmaIsoM',sqrt(trace(S)/2),'sigmaMaxM',sqrt(max(eig(S))), ...
    'parts',struct('receiver',2*sp^2,'prediction',trace(prediction), ...
        'drift',trace(drift),'valve',trace(valveCov)), ...
    'valve',valveInfo);
end
