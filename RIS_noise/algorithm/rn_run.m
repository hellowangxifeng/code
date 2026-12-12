function R = rn_run(c)
%RN_RUN 7-curve pure-AWGN comparison (4 RIS_dynamic schemes + 3 published baselines)
%   + standalone analytical exclusion proof for background light & solar glint.
if nargin==0, c = rn_config('smoke'); end
if ~isfolder(c.output), mkdir(c.output); end
clock = tic;

fprintf('[RIS_noise] profile = %s | pure AWGN optics | RIS_dynamic cache: %s\n', ...
    c.profile,c.dynamicCacheFolder);
cache = rn_load_dynamic_cache(c);

fprintf('[RIS_noise] Step 1/2: Standalone analytical noise-exclusion proof (not in optical sim)...\n');
screening = rn_noise_screening(c);
h = screening.highlights;
fprintf('  - Diffuse background shot worst-case (30 nm, 1 GHz): +%.4f dB -> EXCLUDE\n', ...
    h.diffuseWorstDB);
fprintf('  - AR-coated RIS glass solar glint (1 nm filter):     +%.4f dB shot, I_glint/I_th = %.3f -> EXCLUDE\n', ...
    h.glintARShotDB,h.glintARCurrentRatio);

fprintf('[RIS_noise] Step 2/2: Evaluating 4 RIS_dynamic schemes + 3 independent published baselines...\n');
baselines = rn_eval_baselines(c,cache);

R = struct('version',c.rnVersion,'profile',c.profile, ...
    'created',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'config',c,'cacheFiles',{cache.files},'motionFiles',{cache.motionFiles}, ...
    'distancesM',cache.distancesM,'windsMps',cache.windsMps, ...
    'screening',screening,'baselines',baselines);

matPath = fullfile(c.output,'ris_noise.mat');
save(matPath,'R','-v7.3');
rn_tables(R,c.output);

fprintf('\n[RIS_noise] Required P_t (dBm) at ABER = %g (pure AWGN, weak/weak):\n',c.rank.targets(1));
[nz,nw] = size(baselines.cond);
for iw = 1:nw
    for iz = 1:nz
        ce = baselines.cond(iz,iw);
        req = ce.turbulence{1}.requiredABER_dBm;
        fprintf(['  U=%2g, z=%2g m | Prop %5.1f | Flat %5.1f | Steer %5.1f | MaxP %5.1f | ' ...
            'B1(Ishida25) %5.1f (%+4.1f dB) | B2(Salam23) %5.1f (%+4.1f dB) | Dir26 %5.1f\n'], ...
            ce.wind,ce.distanceM,req(1),req(2),req(3),req(4), ...
            req(5),req(5)-req(1),req(6),req(6)-req(1),req(7));
    end
end
fprintf('[RIS_noise] Saved %s & CSV tables (%.2f s)\n',matPath,toc(clock));
end
