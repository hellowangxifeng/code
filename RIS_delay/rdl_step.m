function out = rdl_step(c,hist,latencyCase,J,poseCov,rateCov)
%RDL_STEP One real-time update: which pose to design the LC program for.
%   out = rdl_step(c,hist)                       nominal latency case
%   out = rdl_step(c,hist,'max')                 'min' | 'nominal' | 'max'
%   out = rdl_step(c,hist,case,J,poseCov,rateCov) also the effective jitter
%   hist: pose samples available now (rdl_predict); hist.t(end) is the
%   physical instant of the newest sample. Returns
%     out.pose       predicted pose (R, p) at the centre of the active window
%     out.tTarget    that instant (s)
%     out.driveAt    when the program must be sent to the LC driver (s)
%     out.window     [start end] of the window in which it dominates (s)
%     out.jitter     rdl_effective_jitter result (if J, poseCov given)
%   A phase designer (e.g. RIS_dynamic rd_phase on a scene built for
%   out.pose) then uses out.jitter.sigmaIsoM instead of sigma_p.
if nargin<3 || isempty(latencyCase), latencyCase = 'nominal'; end
L = rdl_latency(c);
k = find(strcmp({L.case},latencyCase),1);
assert(~isempty(k),'rdl:Case','Unknown latency case "%s".',latencyCase);
t0 = hist.t(end);
tTarget = t0+L(k).horizonS;
pose = rdl_predict(c,hist,tTarget);
out = struct('pose',pose,'tTarget',tTarget,'driveAt',t0+L(k).driveDelayMs/1000, ...
    'window',t0+L(k).windowMs/1000,'latency',L(k),'jitter',[]);
if nargin>=5
    if nargin<6, rateCov = []; end
    out.jitter = rdl_effective_jitter(c,J,poseCov,rateCov,L(k).holdS);
end
end
