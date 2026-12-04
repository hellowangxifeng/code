function s = rdl_effective_jitter(c,J,poseCov,rateCov,holdS)
%RDL_EFFECTIVE_JITTER Receiver jitter seen by the phase design after prediction.
%   s = rdl_effective_jitter(c,J,poseCov)                 prediction residual only
%   s = rdl_effective_jitter(c,J,poseCov,rateCov,holdS)   + drift in the LC window
%   J        2x6 spot Jacobian (rdl_jacobian)
%   poseCov  6x6 second moment of the prediction error (rdl_backtest .cov)
%   rateCov  6x6 covariance of the pose rate (rdl_backtest .rateCov)
%   holdS    length of the window in which one LC program is active (s);
%            the program is designed for the window centre, so the pose
%            drift contributes T_u^2/12 times the rate covariance.
%       Sigma_eff = sigma_p^2 I + J poseCov J^T + (T_u^2/12) J rateCov J^T
%   This is the jitter that replaces sigma_p in the robust-spot width
%   (RIS_dynamic rd_phase widths, 第三章 eq. c3_eff_jitter).
%   s.cov (2x2), s.sigmaIsoM = sqrt(trace/2), s.sigmaMaxM, s.parts (m^2).
sp = c.geometry.positionSigmaM;
prediction = J*poseCov*J.';
drift = zeros(2);
if nargin>=5 && ~isempty(rateCov)
    drift = J*rateCov*J.'*holdS^2/12;
end
S = sp^2*eye(2)+prediction+drift;
S = (S+S.')/2;
s = struct('cov',S,'sigmaIsoM',sqrt(trace(S)/2),'sigmaMaxM',sqrt(max(eig(S))), ...
    'parts',struct('receiver',2*sp^2,'prediction',trace(prediction),'drift',trace(drift)));
end
