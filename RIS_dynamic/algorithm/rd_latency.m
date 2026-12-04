function L = rd_latency(c,profile)
%RD_LATENCY End-to-end RIS phase-update latency budget and prediction horizon.
%   L = rd_latency(c)
%   L = rd_latency(c,profile)   profile in {'ideal','min','nominal','max'}
%
%   Hardware ranges (Requirement 3):
%     Pose acquisition  T_acq :  5 - 10 ms  (nominal  7.5 ms)
%     Phase computation T_cmp :  1 -  5 ms  (nominal  3.0 ms)
%     Driver comm       T_com :  1 -  5 ms  (nominal  3.0 ms)
%     LC 10-90% rise    t_r   : 10 - 60 ms  (nominal 35.0 ms)
%   First-order LC response: tau = t_r / ln(9), t_50 = tau * ln(2), update
%   period T_u = t_r, and midpoint prediction horizon
%     h = T_acq + T_cmp + T_com + t_50 + T_u / 2.
if nargin<2 || isempty(profile)
    profile = 'nominal';
    if isfield(c,'delay') && isfield(c.delay,'profile') && ~isempty(c.delay.profile)
        profile = c.delay.profile;
    end
end

switch lower(profile)
    case 'ideal'
        acq = 0; cmp = 0; com = 0; tr = 0; tu = 0;
    case 'min'
        acq = 5e-3; cmp = 1e-3; com = 1e-3; tr = 10e-3; tu = 10e-3;
    case 'nominal'
        acq = 7.5e-3; cmp = 3e-3; com = 3e-3; tr = 35e-3; tu = 35e-3;
    case 'max'
        acq = 10e-3; cmp = 5e-3; com = 5e-3; tr = 60e-3; tu = 60e-3;
    case 'custom'
        d = c.delay;
        acq = d.acquisitionS; cmp = d.computeS; com = d.commS;
        tr = d.lcRiseS; tu = d.updatePeriodS;
    otherwise
        error('rd:LatencyProfile','Unknown latency profile "%s".',profile);
end

driveDelayS = acq+cmp+com;
tauS = tr/log(9);
t50S = tauS*log(2);
windowStartS = driveDelayS+t50S;
windowEndS = windowStartS+tu;
horizonS = windowStartS+0.5*tu;

L = struct('profile',lower(profile),'acquisitionS',acq,'computeS',cmp,'commS',com, ...
    'driveDelayS',driveDelayS,'lcRise10to90S',tr,'tauS',tauS,'t50S',t50S, ...
    'updatePeriodS',tu,'windowStartS',windowStartS,'windowEndS',windowEndS, ...
    'horizonS',horizonS,'horizonMs',1e3*horizonS);
end
