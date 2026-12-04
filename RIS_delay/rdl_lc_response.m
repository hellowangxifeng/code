function r = rdl_lc_response(model,riseMs)
%RDL_LC_RESPONSE Step response of the LC phase after a new program is loaded.
%   r = rdl_lc_response(model,riseMs), riseMs = 10 %->90 % switching time.
%   The loaded phase moves from the old to the new program as
%       phi(t) = phi_old + s(t) (phi_new - phi_old),   t from the drive edge,
%   'first_order':  s(t) = 1 - exp(-t/tau),  tau = riseMs/ln 9
%   'linear'     :  s(t) = min(1, t/T),       T   = riseMs/0.8
%   Returns s (function handle of t in ms), tau, and the 50 % / 90 % / 99 %
%   times. t50 is the instant from which the new program dominates; it is
%   the LC part of the prediction horizon (rdl_latency).
switch model
    case 'first_order'
        tau = riseMs/log(9);
        s = @(t) (t>0).*(1-exp(-max(t,0)/tau));
        t50 = tau*log(2); t90 = tau*log(10); t99 = tau*log(100);
    case 'linear'
        T = riseMs/0.8;
        tau = T/2;
        s = @(t) min(1,max(0,t/T));
        t50 = T/2; t90 = 0.9*T; t99 = 0.99*T;
    otherwise
        error('rdl:LcModel','Unknown LC response model "%s".',model);
end
r = struct('model',model,'riseMs',riseMs,'tauMs',tau,'t50Ms',t50,'t90Ms',t90, ...
    't99Ms',t99,'fraction',s);
end
