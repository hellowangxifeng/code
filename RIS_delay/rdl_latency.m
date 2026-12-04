function L = rdl_latency(c)
%RDL_LATENCY Delay chain, update period and prediction horizon (min / nominal / max).
%   L = rdl_latency(c) returns a 1x3 struct array for the cases
%   'min', 'nominal', 'max' of rdl_config. Time line of one update, with
%   t = 0 the physical instant of the pose sample:
%
%     0 ............ T_acq ........ +T_cmp ........ +T_com = D   (drive edge)
%     D + t50                  new LC program dominates (s >= 0.5)
%     D + t50 + T_u            next program dominates -> this one ends
%
%   The program is therefore effective on [D+t50, D+t50+T_u] and is
%   designed for the pose PREDICTED at the window centre
%       h = T_acq + T_cmp + T_com + t50 + T_u/2              (horizon)
%   The pose drift inside the window (length T_u) is a residual that the
%   robust spot must absorb (rdl_effective_jitter, holdS = T_u).
%   T_u defaults to the LC 10-90 % time: a faster update never lets the
%   previous program settle.
names = {'min','nominal','max'};
L = struct('case',names,'acquireMs',[],'computeMs',[],'commMs',[],'driveDelayMs',[], ...
    'lc',[],'updateMs',[],'horizonMs',[],'horizonS',[],'windowMs',[],'holdS',[]);
for k = 1:3
    lc = rdl_lc_response(c.latency.lcModel,c.latency.lcResponseMs(k));
    Tu = c.latency.updateMs;
    if isempty(Tu)
        Tu = c.latency.lcResponseMs(k);
    elseif numel(Tu)==3
        Tu = Tu(k);
    end
    D = c.latency.acquireMs(k)+c.latency.computeMs(k)+c.latency.commMs(k);
    h = D+lc.t50Ms+Tu/2;
    L(k).acquireMs = c.latency.acquireMs(k);
    L(k).computeMs = c.latency.computeMs(k);
    L(k).commMs = c.latency.commMs(k);
    L(k).driveDelayMs = D;
    L(k).lc = lc;
    L(k).updateMs = Tu;
    L(k).horizonMs = h;
    L(k).horizonS = h/1000;
    L(k).windowMs = [D+lc.t50Ms,D+lc.t50Ms+Tu];
    L(k).holdS = Tu/1000;
end
end
