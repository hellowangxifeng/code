function out = rd_validate_onedrive(c,options)
%RD_VALIDATE_ONEDRIVE External real-tank validation of delay prediction & safety valve.
%   out = rd_validate_onedrive()
%   out = rd_validate_onedrive(c, options)
%
%   Reuses RIS_delay (rd_delay) and RIS_dynamic direct link-budget optimal width
%   (rd_link_budget / rd_optimal_width) on real tank 6-DOF trajectories from
%   date_set/OneDrive/LCS_DesignPretension/IrregularWaves (Operative + Extreme).
%   Only Time + 6-DOF columns are used (duplicated WaveProbe columns ignored).
%
%   Scale handling:
%     - Default main validation uses options.scaleMode = 'prototype' (Froude 1:96:
%       L_full = 96*L_model, t_full = sqrt(96)*t_model, 100 Hz PCHIP resampled),
%       aligning wave frequencies (~0.08-0.16 Hz) with RIS_float and rd_delay.
%       Writes onedrive_delay_validation.csv and fig10_onedrive_validation.
%     - Set options.runModelStress = true (or options.scaleMode = 'model_stress')
%       to run the unscaled 1:96 model-scale record separately as an explicitly
%       labelled extreme high-frequency stress test (~9.8x accelerated; 42 ms
%       corresponds to ~0.41 s prototype horizon).
%       Writes onedrive_model_stress_validation.csv and fig10b_onedrive_model_stress.

if nargin<1 || isempty(c), c = rd_config('smoke'); end
if nargin<2 || isempty(options), options = struct(); end
paths = rd_setup();

opt.scaleMode = 'prototype';
opt.scaleRatio = 96;
opt.runModelStress = false;
opt.distanceM = c.main.distanceM;
opt.profiles = {'min','nominal','max'};
opt.predictors = {'hold','cv','ca','ar','vff_ar','harmonic','auto'};
opt.timeRangeS = [];                % [] -> rd_motion_onedrive default per scaleMode
opt.outputFolder = fullfile(c.output);
opt.makeFigure = true;
fn = fieldnames(options);
for i = 1:numel(fn)
    opt.(fn{i}) = options.(fn{i});
end
opt.scaleMode = validatestring(lower(char(opt.scaleMode)),{'prototype','model_stress'});

odRoot = fullfile(paths.root,'date_set','OneDrive','LCS_DesignPretension','IrregularWaves');
caseDefs = {
    'OP01 (Ws=3 m/s)',  'operative', fullfile(odRoot,'Operative','Data','095_IW_OP_01.csv');
    'OP04 (Ws=9 m/s)',  'operative', fullfile(odRoot,'Operative','Data','098_IW_OP_04.csv');
    'OP12 (Ws=25 m/s)', 'operative', fullfile(odRoot,'Operative','Data','106_IW_OP_12.csv');
    'EX01 (100-yr)',    'extreme',   fullfile(odRoot,'Extreme','Data','107_IW_EX_PR_s01.csv');
    'EX04 (100-yr)',    'extreme',   fullfile(odRoot,'Extreme','Data','117_IW_EX_PR_s04.csv');
};
if isfield(options,'cases') && ~isempty(options.cases)
    caseDefs = options.cases;
end

avail = cellfun(@(f) isfile(f),caseDefs(:,3));
assert(any(avail),'rd:OneDriveMissing', ...
    'No OneDrive IrregularWaves CSV files found under %s.',odRoot);
caseDefs = caseDefs(avail,:);

out = runSingleScale(c,caseDefs,opt);

if opt.runModelStress && strcmp(opt.scaleMode,'prototype')
    optStress = opt;
    optStress.scaleMode = 'model_stress';
    optStress.runModelStress = false;
    optStress.timeRangeS = [20 80];
    out.modelStress = runSingleScale(c,caseDefs,optStress);
end
end

function res = runSingleScale(c,caseDefs,opt)
g0 = wris_reference(c);
g0.hIn = c.ris.thickness*c.optics.screenFraction;
g0.hOut = c.ris.thickness-g0.hIn;
g0.zTop = c.ris.thickness;
Zc = g0.pRis(3)+g0.hIn;
zMain = opt.distanceM;
Z = Zc+zMain;

nCases = size(caseDefs,1);
nProf = numel(opt.profiles);
nPred = numel(opt.predictors);
rows = cell(nCases*nProf*nPred,1);
valveRows = cell(nCases,1);
idx = 0;

for ic = 1:nCases
    label = caseDefs{ic,1};
    csvPath = caseDefs{ic,3};
    loadOpt = struct('scaleMode',opt.scaleMode,'scaleRatio',opt.scaleRatio, ...
        'calmRefCenterM',g0.pRis,'label',label);
    if ~isempty(opt.timeRangeS)
        loadOpt.timeRangeS = opt.timeRangeS;
    end
    m = rd_motion_onedrive(csvPath,loadOpt);

    % Evaluate near the peak angular-rate instant in the final third (preserves >=45 s causal prefix)
    tCutMin = m.t(1)+0.65*(m.t(end)-m.t(1));
    tCutMax = m.t(end)-0.25;
    candIdx = find(m.t>=tCutMin & m.t<=tCutMax);
    angRate = zeros(size(candIdx));
    for j = 1:numel(candIdx)
        k = candIdx(j);
        if k>1
            angRate(j) = norm(rdl_so3_log(m.rotationMatrix(:,:,k-1).'*m.rotationMatrix(:,:,k)))/ ...
                max(m.t(k)-m.t(k-1),1e-6);
        end
    end
    [~,jPeak] = max(angRate);
    kEval = candIdx(jPeak);
    tEval = m.t(kEval);

    pTrue = m.bottomCenter(:,kEval);
    RTrue = m.rotationMatrix(:,:,kEval);
    pTxEval = g0.pTx;
    dTx = g0.dTx; RTx = g0.RTx;
    if c.tx.trackBoard
        dTry = (pTrue-pTxEval)/norm(pTrue-pTxEval);
        % If extreme prototype horizontal watch-circle surge (>3-5 m) pushes
        % incidence toward water-air TIR (48.75 deg), follow horizontal drift
        % while keeping true vertical heave pTrue(3) and true tilt RTrue intact.
        if acosd(max(-1,min(1,dTry(3))))>43
            pTxEval = g0.pTx+[pTrue(1:2)-g0.pRis(1:2);0];
            dTry = (pTrue-pTxEval)/norm(pTrue-pTxEval);
        end
        dTx = dTry;
        RTx = alignVectors(g0.dTx,dTx)*g0.RTx;
    end
    gTrue = rp_geometry(c,struct('t',tEval,'rotationMatrix',RTrue,'bottomCenter',pTrue), ...
        struct('position',pTxEval,'direction',dTx,'rotation',RTx), ...
        struct('position',[pTrue(1:2);Z],'nominal',[pTrue(1:2);Z]),1);
    gTrue.rxPlaneZ = Z;
    baseTrue = rd_active_tiles(c,gTrue);
    q0 = rd_rx_direction(c,baseTrue);
    [targetMain,~] = rp_carrier_landing(c,gTrue,[0 0],q0);
    budgetIdeal = rd_link_budget(c,gTrue,baseTrue,targetMain,[], ...
        (c.study.positionSigmaM^2)*eye(2),c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
    pReqIdealDBm = solveTargetDBm(c,budgetIdeal,'robust','op',c.rank.targets(2));

    fprintf(['[onedrive:%s] %s (%s): dur %.1f s, RMS tilt %.2f deg (max %.2f), ' ...
        'heave range %.2f m, eval t=%.2f s\n'], ...
        opt.scaleMode,label,m.meta.regime,m.meta.durationS,m.meta.rmsTiltDeg, ...
        m.meta.maxTiltDeg,m.meta.heaveRangeM,tEval);

    for ip = 1:nProf
        prof = opt.profiles{ip};
        lat = rd_delay('latency',c,prof);
        eqHorizonMs = lat.horizonMs*m.meta.equivalentProtoHorizonFactor;
        for im = 1:nPred
            meth = opt.predictors{im};
            [pred,st] = rd_delay('predict',c,m,tEval,prof,meth);
            jitBase = rd_delay('jitter',c,gTrue,baseTrue,targetMain,zMain,lat, ...
                st.poseCov,st.rateCov);
            jitValve = rd_delay('jitter',c,gTrue,baseTrue,targetMain,zMain,lat, ...
                st.poseCov,st.rateCov,st.recentInnovCov);
            budgetBase = rd_link_budget(c,gTrue,baseTrue,targetMain,[],jitBase.covEff, ...
                c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
            pReqBaseDBm = solveTargetDBm(c,budgetBase,'robust','op',c.rank.targets(2));
            idx = idx+1;
            rows{idx} = table(string(opt.scaleMode),m.meta.froudeScaleRatio, ...
                string(label),m.meta.regime,m.meta.rmsTiltDeg,m.meta.maxTiltDeg, ...
                string(prof),lat.horizonMs,eqHorizonMs,string(meth),string(st.selectedMethod), ...
                st.covSamples,100*st.rmsPosM,st.rmsAngleDeg,100*pred.posErrorM, ...
                pred.angleErrorDeg,100*jitBase.sigmaIsoM,100*jitValve.sigmaIsoM, ...
                jitValve.valve.active,jitValve.valve.ratio,pReqBaseDBm, ...
                pReqBaseDBm-pReqIdealDBm, ...
                'VariableNames',{'scaleMode','froudeScaleRatio', ...
                'caseLabel','regime','rmsTiltDeg','maxTiltDeg', ...
                'latencyProfile','horizonMs','equivalentProtoHorizonMs','predictor', ...
                'selectedMethod','covSamples','rmsPosErrorCm','rmsAngleErrorDeg', ...
                'peakPosErrorCm','peakAngleErrorDeg','sigmaEffCm','sigmaEffValveCm', ...
                'valveActive','valveRatio','modelPreqOP_dBm','powerPenaltyDB'});
        end
    end

    % Peak-transient safety-valve check at nominal latency using vff_ar
    latNom = rd_delay('latency',c,'nominal');
    [predPeak,stPeak] = rd_delay('predict',c,m,tEval,'nominal','vff_ar');
    jitNoValve = rd_delay('jitter',c,gTrue,baseTrue,targetMain,zMain,latNom, ...
        stPeak.poseCov,stPeak.rateCov);
    jitWithValve = rd_delay('jitter',c,gTrue,baseTrue,targetMain,zMain,latNom, ...
        stPeak.poseCov,stPeak.rateCov,stPeak.recentInnovCov);
    bNo = rd_link_budget(c,gTrue,baseTrue,targetMain,[],jitNoValve.covEff, ...
        c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
    bYes = rd_link_budget(c,gTrue,baseTrue,targetMain,[],jitWithValve.covEff, ...
        c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
    PtRef = 10^(pReqIdealDBm/10)/1000;
    wNo = rd_optimal_width(c,bNo,'robust','op',PtRef);
    wYes = rd_optimal_width(c,bYes,'robust','op',PtRef);
    valveRows{ic} = table(string(opt.scaleMode),string(label),m.meta.regime,tEval, ...
        predPeak.angleErrorDeg,100*jitNoValve.sigmaIsoM,100*jitWithValve.sigmaIsoM, ...
        jitWithValve.valve.active,jitWithValve.valve.ratio,100*wNo.widthM,100*wYes.widthM, ...
        'VariableNames',{'scaleMode','caseLabel','regime','evalTimeS','peakAngleErrorDeg', ...
        'sigmaEffNoValveCm','sigmaEffValveCm','valveActive','valveRatio', ...
        'optWidthNoValveCm','optWidthValveCm'});
end

tbl = vertcat(rows{1:idx});
valveTbl = vertcat(valveRows{:});

if ~isfolder(opt.outputFolder), mkdir(opt.outputFolder); end
if strcmp(opt.scaleMode,'prototype')
    csvName = 'onedrive_delay_validation.csv';
    figName = 'fig10_onedrive_validation';
else
    csvName = 'onedrive_model_stress_validation.csv';
    figName = 'fig10b_onedrive_model_stress';
end
csvOut = fullfile(opt.outputFolder,csvName);
writetable(tbl,csvOut);

figFiles = strings(0,1);
if opt.makeFigure
    figFolder = fullfile(opt.outputFolder,'figures');
    if ~isfolder(figFolder), mkdir(figFolder); end
    o = struct('outputFolder',figFolder,'fontName','Times New Roman','fontSize',9, ...
        'lineWidth',1.2,'winnerLineWidth',2.1,'resolution',300,'visible','off', ...
        'formats',{{'png','fig'}},'distanceM',zMain,'scaleMode',opt.scaleMode, ...
        'scaleRatio',opt.scaleRatio,'figureName',figName);
    figFiles = rd_fig_onedrive(tbl,o);
end

res = struct('scaleMode',string(opt.scaleMode),'table',tbl,'valveTable',valveTbl, ...
    'csvFile',string(csvOut),'figures',figFiles);
fprintf('[onedrive:%s] validation saved to %s (%d rows)\n',opt.scaleMode,csvOut,height(tbl));
end

function dBm = solveTargetDBm(c,budget,family,metric,targetRisk)
lo = -5; hi = 90;
solHi = rd_optimal_width(c,budget,family,metric,10^(hi/10)/1000);
rHi = solHi.predictedOP(1);
if strcmp(metric,'aber'), rHi = solHi.predictedABER(1); end
if rHi>targetRisk, dBm = Inf; return; end
for it = 1:26
    mid = 0.5*(lo+hi);
    sol = rd_optimal_width(c,budget,family,metric,10^(mid/10)/1000);
    r = sol.predictedOP(1);
    if strcmp(metric,'aber'), r = sol.predictedABER(1); end
    if r<=targetRisk, hi = mid; else, lo = mid; end
end
dBm = hi;
end

function Q = alignVectors(a,b)
v = cross(a,b);
s = norm(v);
if s<1e-12, Q = eye(3); return; end
K = [0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0]/s;
Q = eye(3)+sin(atan2(s,dot(a,b)))*K+(1-dot(a,b))*(K*K);
end
