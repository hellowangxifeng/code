function R = rd_run(c)
%RD_RUN Dynamic-sea RIS study: direct optimal synthesis, service region, delay & benchmarks.
%   R = rd_run(c) computes:
%     1. Condition checkpoints (rd_scene + rd_condition): 99.9%-covered tiles,
%        causal latency pose prediction, direct optimal RIS programs, complex
%        field + independent MC check, and rough-sea no-RIS MC.
%     2. Channel evaluation & required-power ranking (rd_evaluate).
%     3. Global RX applicability / service region across sea states (rd_service_region).
%     4. Route A vs Route B runtime/precision & delay predictor benchmark (rd_compare_routes).
if nargin==0, c = rd_config(); end
rd_check(c);
if ~isfolder(c.output), mkdir(c.output); end
z = c.scene.distancesM;
U = c.sea.windsMps;
C = cell(numel(z),numel(U));
physical = rd_physical(c);
code = [rd_code_hash('direct') rd_code_hash('field')];
clock = tic;
for iw = 1:numel(U)
    files = arrayfun(@(zz) fullfile(c.cache.folder,sprintf('condition_U%g_z%g.mat',U(iw),zz)), ...
        z,'UniformOutput',false);
    prints = arrayfun(@(zz) struct('physical',physical,'wind',U(iw),'z',zz,'code',code), ...
        z,'UniformOutput',false);
    need = ~cellfun(@(f,p) rd_cache_valid(f,p,c.run.resume),files,prints);
    s = [];
    if any(need), s = rd_scene(c,U(iw)); end
    for iz = 1:numel(z)
        C{iz,iw} = rd_cached(files{iz},prints{iz},@() rd_condition(c,s,z(iz)),c.run.resume);
    end
    clear s
    fprintf('[run] U = %g m/s done (%.1f min)\n',U(iw),toc(clock)/60);
end

R = rd_evaluate(c,C);
fprintf('[run] computing RX service region (99.9%% covered tiles)...\n');
R.serviceRegion = rd_service_region(c);
if exist('rd_compare_routes','file')==2
    fprintf('[run] benchmarking Route A vs Route B and latency predictors...\n');
    R.comparison = rd_compare_routes(c,R);
end

save(fullfile(c.output,'ris_dynamic.mat'),'R','-v7.3');
rd_tables(R,c.output);

fprintf('\n[run] required P_t (dBm) for ABER = %g, main channel; * = best RIS optimizer\n',c.rank.targets(1));
for iw = 1:numel(U)
    for iz = 1:numel(z)
        k = R.cond(iz,iw).rank{1}.aber;
        mark = repmat({' '},1,5); mark(k.winners) = {'*'};
        fprintf('  U = %2g m/s, z = %2g m |',U(iw),z(iz));
        for j = 1:5
            fprintf(' %s %6.1f%s',R.schemeShort{j},k.requiredDBm(j),mark{j});
        end
        fprintf(' | clear: %d\n',k.clear);
    end
end
fprintf('[run] results saved to %s (%.1f min)\n',fullfile(c.output,'ris_dynamic.mat'),toc(clock)/60);
end
