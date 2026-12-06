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
%   Evaluates:
%     1. Strictly causal pose prediction across {'hold','cv','ca','ar','vff_ar',
%        'harmonic','auto'} and latency profiles {'min','nominal','max'}.
%     2. Innovation-driven safety-valve behavior at the peak angular-rate
%        (rogue-wave / extreme-crest) instant of each record.
%   Writes onedrive_delay_validation.csv and fig10_onedrive_validation.png/.fig.

if nargin<1 || isempty(c), c = rd_config('smoke'); end
if nargin<2 || isempty(options), options = struct(); end
paths = rd_setup();

opt.distanceM = c.main.distanceM;
opt.profiles = {'min','nominal','max'};
opt.predictors = {'hold','cv','ca','ar','vff_ar','harmonic','auto'};
opt.timeRangeS = [20 80];
opt.outputFolder = fullfile(c.output);
opt.makeFigure = true;
fn = fieldnames(options);
for i = 1:numel(fn)
    opt.(fn{i}) = options.(fn{i});
end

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

% Keep only files that exist locally
avail = cellfun(@(f) isfile(f),caseDefs(:,3));
assert(any(avail),'rd:OneDriveMissing', ...
    'No OneDrive IrregularWaves CSV files found under %s.',odRoot);
caseDefs = caseDefs(avail,:);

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
    m = rd_motion_onedrive(csvPath,struct('timeRangeS',opt.timeRangeS, ...
        'calmRefCenterM',g0.pRis,'label',label));

    % Evaluate near the peak-activity instant in the last third (preserves >=35 s causal prefix)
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
    dTx = g0.dTx; RTx = g0.RTx;
    if c.tx.trackBoard
        dTx = (pTrue-g0.pTx)/norm(pTrue-g0.pTx);
        RTx = alignVectors(g0.dTx,dTx)*g0.RTx;
    end
    gTrue = rp_geometry(c,struct('t',tEval,'rotationMatrix',RTrue,'bottomCenter',pTrue), ...
        struct('position',g0.pTx,'direction',dTx,'rotation',RTx), ...
        struct('position',[pTrue(1:2);Z],'nominal',[pTrue(1:2);Z]),1);
    gTrue.rxPlaneZ = Z;
    baseTrue = rd_active_tiles(c,gTrue);
    q0 = rd_rx_direction(c,baseTrue);
    [targetMain,~] = rp_carrier_landing(c,gTrue,[0 0],q0);
    budgetIdeal = rd_link_budget(c,gTrue,baseTrue,targetMain,[], ...
        (c.study.positionSigmaM^2)*eye(2),c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
    pReqIdealDBm = solveTargetDBm(c,budgetIdeal,'robust','op',c.rank.targets(2));

    fprintf('[onedrive] %s (%s): RMS tilt %.2f deg, max %.2f deg, eval t=%.2f s\n', ...
        label,m.meta.regime,m.meta.rmsTiltDeg,m.meta.maxTiltDeg,tEval);

    for ip = 1:nProf
        prof = opt.profiles{ip};
        lat = rd_delay('latency',c,prof);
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
            rows{idx} = table(string(label),m.meta.regime,m.meta.rmsTiltDeg,m.meta.maxTiltDeg, ...
                string(prof),lat.horizonMs,string(meth),string(st.selectedMethod), ...
                st.covSamples,100*st.rmsPosM,st.rmsAngleDeg,100*pred.posErrorM, ...
                pred.angleErrorDeg,100*jitBase.sigmaIsoM,100*jitValve.sigmaIsoM, ...
                jitValve.valve.active,jitValve.valve.ratio,pReqBaseDBm, ...
                pReqBaseDBm-pReqIdealDBm, ...
                'VariableNames',{'caseLabel','regime','rmsTiltDeg','maxTiltDeg', ...
                'latencyProfile','horizonMs','predictor','selectedMethod', ...
                'covSamples','rmsPosErrorCm','rmsAngleErrorDeg','peakPosErrorCm', ...
                'peakAngleErrorDeg','sigmaEffCm','sigmaEffValveCm','valveActive', ...
                'valveRatio','modelPreqOP_dBm','powerPenaltyDB'});
        end
    end

    % Peak-transient safety-valve check at nominal latency using vff_ar
    latNom = rd_delay('latency',c,'nominal');
    [predPeak,stPeak] = rd_delay('predict',c,m,tEval,'nominal','vff_ar');
    jitNoValve = rd_delay('jitter',c,gTrue,baseTrue,targetMain,zMain,latNom, ...
        stPeak.poseCov,stPeak.rateCov);
    % Include immediate causal innovation burst right before peak
    innovPeak = max(0.5,1)*stPeak.recentInnovCov;
    jitWithValve = rd_delay('jitter',c,gTrue,baseTrue,targetMain,zMain,latNom, ...
        stPeak.poseCov,stPeak.rateCov,innovPeak);
    bNo = rd_link_budget(c,gTrue,baseTrue,targetMain,[],jitNoValve.covEff, ...
        c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
    bYes = rd_link_budget(c,gTrue,baseTrue,targetMain,[],jitWithValve.covEff, ...
        c.metrics.turbulence{1,1},c.metrics.turbulence{1,2});
    PtRef = 10^(pReqIdealDBm/10)/1000;
    wNo = rd_optimal_width(c,bNo,'robust','op',PtRef);
    wYes = rd_optimal_width(c,bYes,'robust','op',PtRef);
    valveRows{ic} = table(string(label),m.meta.regime,tEval,predPeak.angleErrorDeg, ...
        100*jitNoValve.sigmaIsoM,100*jitWithValve.sigmaIsoM,jitWithValve.valve.active, ...
        jitWithValve.valve.ratio,100*wNo.widthM,100*wYes.widthM, ...
        'VariableNames',{'caseLabel','regime','evalTimeS','peakAngleErrorDeg', ...
        'sigmaEffNoValveCm','sigmaEffValveCm','valveActive','valveRatio', ...
        'optWidthNoValveCm','optWidthValveCm'});
end

tbl = vertcat(rows{1:idx});
valveTbl = vertcat(valveRows{:});

if ~isfolder(opt.outputFolder), mkdir(opt.outputFolder); end
csvOut = fullfile(opt.outputFolder,'onedrive_delay_validation.csv');
writetable(tbl,csvOut);

figFiles = strings(0,1);
if opt.makeFigure
    figFolder = fullfile(opt.outputFolder,'figures');
    if ~isfolder(figFolder), mkdir(figFolder); end
    o = struct('outputFolder',figFolder,'fontName','Times New Roman','fontSize',9, ...
        'lineWidth',1.2,'winnerLineWidth',2.1,'resolution',300,'visible','off', ...
        'formats',{{'png','fig'}},'distanceM',zMain);
    figFiles = rd_fig_onedrive(tbl,o);
end

out = struct('table',tbl,'valveTable',valveTbl,'csvFile',string(csvOut),'figures',figFiles);
fprintf('[onedrive] validation saved to %s (%d rows)\n',csvOut,height(tbl));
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
