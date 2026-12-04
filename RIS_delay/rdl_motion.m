function m = rdl_motion(c,wind)
%RDL_MOTION Six-DOF RIS motion record for the delay study.
%   m = rdl_motion(c,wind) returns m.t (1xN, s), m.R (3x3xN), m.p (3xN,
%   lower-face centre), m.source. By default the record comes from
%   sea_wave/RIS_float through RIS_dynamic/rd_motion (same sea, seed and
%   wind direction as RIS_dynamic), saved every c.motion.dt seconds. The
%   checkpoint goes to RIS_delay/results/cache, never into RIS_dynamic.
%   With c.motion.useSynthetic, or if RIS_dynamic cannot be reached, a
%   synthetic harmonic record (rdl_synthetic_motion) is used instead.
if ~c.motion.useSynthetic
    try
        root = fileparts(fileparts(mfilename('fullpath')));
        addpath(fullfile(root,'RIS_dynamic','algorithm'));
        cr = rd_config();
        cr.ris.dt = c.motion.dt;
        cr.ris.duration = c.motion.duration;
        cr.cache.folder = fullfile(c.output,'cache');
        raw = rd_motion(cr,wind,cr.ris.seed);
        m = struct('t',raw.t(:).','R',raw.rotationMatrix,'p',raw.bottomCenter, ...
            'source','sea_wave/RIS_float','wind',wind);
        return
    catch err
        warning('rdl:Motion','RIS_float motion unavailable (%s); using synthetic motion.', ...
            err.message);
    end
end
m = rdl_synthetic_motion(c,wind);
end
