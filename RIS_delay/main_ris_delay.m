%% RIS_delay one-click entry: latency budget, pose prediction, effective jitter
% Press F5. Steps:
%   1. latency chain and prediction horizon (min / nominal / max)
%   2. six-DOF motion per wind (sea_wave/RIS_float via RIS_dynamic, cached
%      in RIS_delay/results/cache), noisy pose stream, back-test of every
%      predictor at the three horizons
%   3. spot Jacobian at z = 10/20/30/50 m and the effective receiver jitter
%      sigma_eff that the robust spot must absorb
% Results: results/ris_delay.mat, results/delay_*.png. See README.md.
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(here);
c = rdl_config();
% c.motion.useSynthetic = true;     % no sea_wave call (quick check)
% c.latency.lcResponseMs = [10 35 60];
methods = {'hold','cv','ca','ar','harmonic','auto'};
if ~isfolder(c.output), mkdir(c.output); end

%% 1. Latency chain
L = rdl_latency(c);
fprintf('\n%-8s %8s %8s %8s %8s %8s %8s %9s\n','case','acq','comp','comm','LC t50', ...
    'T_u','drive','horizon');
for k = 1:3
    fprintf('%-8s %8.1f %8.1f %8.1f %8.1f %8.1f %8.1f %9.1f  ms\n',L(k).case,L(k).acquireMs, ...
        L(k).computeMs,L(k).commMs,L(k).lc.t50Ms,L(k).updateMs,L(k).driveDelayMs,L(k).horizonMs);
end
horizons = [L.horizonS];

%% 2-3. Back-test and effective jitter per wind
out = struct('wind',{},'source',{},'bt',{},'jitter',{});
for wind = c.motion.windsMps
    m = rdl_motion(c,wind);
    fprintf('\n[U = %g m/s] motion: %s, %.0f s\n',wind,m.source,m.t(end)-m.t(1));
    bt = rdl_backtest(c,m,horizons,methods);
    fprintf('%-9s','method');
    fprintf('   h=%5.1f ms (deg / cm)',1000*horizons);
    fprintf('\n');
    for q = 1:numel(methods)
        fprintf('%-9s',methods{q});
        fprintf('   %8.3f / %6.2f      ',[bt.rmsAngleDeg(q,:);100*bt.rmsPositionM(q,:)]);
        fprintf('\n');
    end
    jitter = struct('distanceM',num2cell(c.geometry.distancesM),'sigmaIsoM',[],'parts',[]);
    Rm = eye(3); pm = zeros(3,1);                % Jacobian about the level board
    for iz = 1:numel(c.geometry.distancesM)
        J = rdl_jacobian(c,Rm,pm,c.geometry.distancesM(iz));
        sig = zeros(numel(methods),3);
        for q = 1:numel(methods)
            for j = 1:3
                s = rdl_effective_jitter(c,J,bt.cov(:,:,q,j),bt.rateCov,L(j).holdS);
                sig(q,j) = s.sigmaIsoM;
            end
        end
        jitter(iz).sigmaIsoM = sig;
        jitter(iz).J = J;
    end
    fprintf('effective jitter sigma_eff (cm) at the nominal horizon, sigma_p = %.0f cm:\n', ...
        100*c.geometry.positionSigmaM);
    fprintf('%-9s',''); fprintf('  z=%3g m',c.geometry.distancesM); fprintf('\n');
    for q = 1:numel(methods)
        fprintf('%-9s',methods{q});
        fprintf('  %7.2f',arrayfun(@(r) 100*r.sigmaIsoM(q,2),jitter));
        fprintf('\n');
    end
    out(end+1) = struct('wind',wind,'source',m.source,'bt',bt,'jitter',jitter); %#ok<SAGROW>
    bt.errors = [];                               % keep the MAT small
    out(end).bt = bt;

    figure('Color','w','Position',[100 100 900 360]);
    tiledlayout(1,2,'TileSpacing','compact');
    nexttile; semilogy(1000*horizons,bt.rmsAngleDeg.','-o','LineWidth',1.2); grid on;
    xlabel('prediction horizon (ms)'); ylabel('rms attitude error (deg)');
    title(sprintf('U = %g m/s',wind)); legend(methods,'Location','southeast');
    nexttile;
    plot(c.geometry.distancesM,100*cell2mat(arrayfun(@(r) r.sigmaIsoM(:,2),jitter,'UniformOutput',false)).', ...
        '-o','LineWidth',1.2); grid on;
    yline(100*c.geometry.positionSigmaM,'k:');
    xlabel('RX height z (m)'); ylabel('\sigma_{eff} (cm), nominal horizon');
    legend(methods,'Location','northwest');
    exportgraphics(gcf,fullfile(c.output,sprintf('delay_U%g.png',wind)),'Resolution',200);
end
save(fullfile(c.output,'ris_delay.mat'),'c','L','out');
fprintf('\nSaved %s\n',fullfile(c.output,'ris_delay.mat'));
