function R = rd_evaluate(c,C)
%RD_EVALUATE Evaluate directly synthesized RIS programs, rankings and tables.
%   C{iz,iw} from rd_condition. At every transmit power P_t, rd_select maps
%   each scheme using ONLY its pre-parameter optimal width trajectory
%   q.directPlan.trajectories{t} (no post-field enumeration). Complex-field
%   and independent MC gains are then evaluated to produce ABER, OP and <P_r>.
P = c.metrics.powerDBm;
Pw = 10.^(P/10)/1000;
T = c.metrics.turbulence;
nt = size(T,1);
[~,design] = min(abs(P-c.metrics.designPowerDBm));
[nz,nw] = size(C);
keys = {'direct','steering','flat_top','robust_aber','robust_op','max_power'};
labels = {'No-RIS Direct: Nennouche','Steering-only: Salam','Flat top','Robust ABER','Robust OP','Max mean power'};
samples = rp_link_samples(c);
lat = rd_delay('latency',c);
holdByWind = cell(1,nw);
for iw = 1:nw
    qRef = C{1,iw};
    m = rd_motion(c,qRef.wind,c.ris.seed);
    [pHold,sHold] = rd_delay('predict',c,m,qRef.pose.timeS,c.delay.profile,'hold');
    holdByWind{iw} = struct('pred',pHold,'stats',sHold);
end
list = cell(nz,nw);
candidateRows = cell(nz,nw);
validationRows = cell(nz,nw);
rankRows = cell(nz,nw);

for iw = 1:nw
    for iz = 1:nz
        q = C{iz,iw};
        E = q.candidates;
        K = numel(E);
        family = string({E.family});
        iSteer = find(family=="steering",1);
        salamHold = struct();
        if ~isempty(iSteer)
            hw = holdByWind{iw};
            J = q.jitter.jacobian;
            covHold = (c.study.positionSigmaM^2)*eye(2) + ...
                J*hw.stats.poseCov*J.' + J*hw.stats.rateCov*J.'*(lat.holdS^2/12);
            sh = rd_salam_hold_gains(c,q,E(iSteer),samples,covHold);
            E(iSteer).gainField = sh.gainField;
            E(iSteer).gainMC = sh.gainMC;
            E(iSteer).outsideMapFraction = sh.outsideMapFraction;
            salamHold = struct('predictor','hold','latencyProfile',lat.profile, ...
                'horizonMs',lat.horizonMs,'sigmaHoldIsoM',sh.sigmaHoldIsoM, ...
                'covHold',sh.covHold,'rmsPosErrorM',hw.stats.rmsPosM, ...
                'rmsAngleErrorDeg',hw.stats.rmsAngleDeg, ...
                'freezePosErrorM',hw.pred.posErrorM,'freezeAngleErrorDeg',hw.pred.angleErrorDeg);
        end
        widths = [E.width];
        spots = [E.spot];
        feasible = [spots.minorRadiusM]>=c.study.minimumWidthM & ...
            [spots.equivalentRadiusM]>=c.study.minimumWidthM & ...
            [spots.axisRatio]<=c.study.maximumAxisRatio & [spots.r50M]>=0.02;
        feasible(family=="steering") = true;
        psi = double(q.psi);
        accepted = psi<=c.study.fovHalfAngleRad;
        curves = cell(1,nt); choices = cell(1,nt); ranks = cell(1,nt);

        % Recompute pre-parameter optimal width trajectories if P or turbulence changed
        trajs = directTrajectories(c,q,Pw);
        fprintf('[evaluate] U = %g m/s, z = %g m (%d direct programs)\n',q.wind,q.distanceM,K);
        for t = 1:nt
            [A,O,M] = metrics(c,E,'gainField',psi,Pw,T(t,:));
            d = rd_link_metrics(c,q.direct.gain,psi,Pw,T{t,1},T{t,2});
            ch = rd_select(family,widths,feasible,c.metrics.policy,design,trajs{t});
            curves{t} = assemble(A,O,M,d,ch);
            choices{t} = int16(ch);
            ranks{t} = rd_rank(curves{t},P,c);
            if t==1
                [AM,OM,MM] = metrics(c,E,'gainMC',psi,Pw,T(t,:));
                mcCurves = assemble(AM,OM,MM,d,ch);
                main = struct('A',A(:,design),'O',O(:,design),'AM',AM(:,design),'OM',OM(:,design));
            end
        end

        ch = choices{1};
        picks = [0,ch(2,design,1),ch(3,design,1),ch(4,design,1),ch(4,design,2),ch(5,design,1)];
        maps = struct('key',keys,'label',labels,'candidate',num2cell(picks), ...
            'x',[],'y',[],'field',[],'mc',[],'spotCenter',[],'spotCovariance',[], ...
            'meanGainField',[],'meanGainMC',[]);
        h = q.direct.mapHalfWidthM;
        bins = size(q.direct.map,1);
        axisM = ((1:bins)-0.5)/bins*2*h-h;
        maps(1).x = q.targetXY(1)+axisM; maps(1).y = q.targetXY(2)+axisM;
        maps(1).field = q.direct.map; maps(1).mc = q.direct.map;
        maps(1).meanGainField = mean(double(q.direct.gain(accepted)));
        maps(1).meanGainMC = maps(1).meanGainField;
        for j = 2:numel(maps)
            e = E(picks(j));
            maps(j).x = e.x; maps(j).y = e.y; maps(j).field = e.mapField; maps(j).mc = e.mapMC;
            maps(j).spotCenter = e.spot.centerXY; maps(j).spotCovariance = e.spot.covarianceM2;
            maps(j).meanGainField = mean(double(e.gainField(accepted)));
            maps(j).meanGainMC = mean(double(e.gainMC(accepted)));
        end

        r = struct();
        r.distanceM = q.distanceM; r.wind = q.wind; r.Z = q.Z;
        r.targetXY = q.targetXY; r.rxRay = q.rxRay; r.q0 = q.q0; r.pose = q.pose;
        r.jitter = q.jitter;
        r.salamHold = salamHold;
        r.directTrajectory = trajs{1};
        r.fovOutageExact = q.fovOutageExact;
        r.family = family; r.width = widths; r.feasible = feasible;
        r.curves = curves; r.mcCurves = mcCurves; r.choice = choices; r.rank = ranks;
        r.maps = maps;
        r.direct = rmfield(q.direct,{'gain','map'});
        r.direct.meanGain = maps(1).meanGainField;
        list{iz,iw} = r;

        gF = arrayfun(@(e) mean(double(e.gainField(accepted))),E);
        gM = arrayfun(@(e) mean(double(e.gainMC(accepted))),E);
        candidateRows{iz,iw} = table(repmat(q.wind,K,1),repmat(q.distanceM,K,1),(1:K).', ...
            family.',widths.',[E.tiles].',[E.coverageFraction].',[E.trueCoverageFraction].', ...
            [E.synthesisMs].',feasible.', ...
            [spots.equivalentRadiusM].',[spots.minorRadiusM].',[spots.axisRatio].', ...
            [spots.r50M].',[spots.r90M].',[E.saturatedPowerFraction].',[E.maxCommandDeg].', ...
            gF.',gM.',(gM./gF-1).',[E.outsideMapFraction].', ...
            ([E.beamletTruncatedPowerW]./[E.pupilPowerW]).', ...
            arrayfun(@(e) e.coherenceRingPowerW(1)/max(e.mapPowerW,realmin),E).', ...
            [E.mapPowerW].',[E.mcMapPowerW].',main.A,main.AM,main.O,main.OM,[E.elapsedSeconds].', ...
            'VariableNames',{'windMps','distanceM','design','family','targetWidthM', ...
            'coveredTiles','designCoverageFraction','trueCoverageFraction', ...
            'synthesisMs','feasible','equivalentRadiusM','minorRadiusM', ...
            'axisRatio','r50M','r90M','saturatedPowerFraction','maxCommandDeg', ...
            'meanGainField','meanGainMC','relativeDifferenceMC','outsideMapFraction', ...
            'beamletTruncatedFraction','ring1CrossPowerFraction','mapPowerFieldW','mapPowerMCW', ...
            'aberFieldAtDesign','aberMCAtDesign','opFieldAtDesign','opMCAtDesign','elapsedSeconds'});
        ids = picks(2:end).';
        validationRows{iz,iw} = table(repmat(q.wind,5,1),repmat(q.distanceM,5,1), ...
            string(keys(2:end)).',ids,gF(ids).',gM(ids).',(gM(ids)./gF(ids)-1).', ...
            [main.A(ids(1:3));main.O(ids(4));main.A(ids(5))], ...
            [main.AM(ids(1:3));main.OM(ids(4));main.AM(ids(5))], ...
            'VariableNames',{'windMps','distanceM','scheme','design','meanGainField','meanGainMC', ...
            'relativeDifferenceMC','riskFieldAtDesign','riskMCAtDesign'});
        rows = cell(nt,1);
        for t = 1:nt
            parts = cell(2,1);
            for k = 1:2
                name = {'aber','op'};
                rk = ranks{t}.(name{k});
                parts{k} = table(repmat(q.wind,5,1),repmat(q.distanceM,5,1),repmat(t,5,1), ...
                    repmat(string(T{t,1}),5,1),repmat(string(T{t,2}),5,1),repmat(string(upper(name{k})),5,1), ...
                    (1:5).',rk.requiredDBm(:),ismember((1:5).',rk.winners),repmat(rk.clear,5,1), ...
                    repmat(rk.gainOverSteeringDB,5,1),repmat(rk.gainOverDirectDB,5,1), ...
                    'VariableNames',{'windMps','distanceM','turbulenceId','ocean','atmosphere', ...
                    'metric','scheme','requiredDBm','winner','clear','bestGainOverSteeringDB', ...
                    'bestGainOverDirectDB'});
            end
            rows{t} = vertcat(parts{:});
        end
        rankRows{iz,iw} = vertcat(rows{:});
    end
end

R = struct();
R.version = c.version;
R.created = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
R.config = c;
R.powerDBm = P;
R.designPowerDBm = P(design);
R.distancesM = c.scene.distancesM;
R.winds = c.sea.windsMps;
R.mainIndex = [find(R.distancesM==c.main.distanceM,1),find(R.winds==c.main.windMps,1)];
R.turbulence = T;
R.schemeNames = {'No-RIS Direct: Nennouche','Steering-only: Salam','Flat top','Robust ABER/OP','Max mean power'};
R.schemeShort = {'NoRIS','Salam','Flat','Rob','MaxP'};
R.directBaseline = struct( ...
    'shortLabel','No-RIS Direct: Nennouche', ...
    'citation','M. Nennouche, M.-A. Khalighi, A. A. Dowhuszko, and D. Merad, "End-to-End Optical Propagation Modeling for Water-to-Air Channels Under Sea Surface and UAV Effects," IEEE Photonics Journal, vol. 18, no. 3, Art. no. 7301222, June 2026.', ...
    'alignmentNote','Aligned W2A rough-sea MC direct-link framework evaluated under the identical 532 nm laser, Neumann wave realization, EGG x GG turbulence, and PIN receiver.');
R.steeringBaseline = struct( ...
    'shortLabel','Steering-only: Salam', ...
    'citation','R. Salam, A. Srivastava, V. A. Bohara, and A. Ashok, "An Optical Intelligent Reflecting Surface-Assisted Underwater Wireless Communication System," IEEE Open Journal of the Communications Society, vol. 4, pp. 1774-1786, Aug. 2023.', ...
    'alignmentNote','Uniform beam-steering OIRS without spot shaping and without sea-surface pose prediction (stale-pose zero-order hold wave-lag covariance Sigma_eff,hold).');
R.cond = reshape([list{:}],nz,nw);
R.candidateTable = vertcat(candidateRows{:});
R.validationTable = vertcat(validationRows{:});
R.rankTable = vertcat(rankRows{:});
schemes = string(R.schemeNames).';
R.rankTable.schemeName = schemes(R.rankTable.scheme);
end

function trajs = directTrajectories(c,q,Pw)
T = c.metrics.turbulence;
nt = size(T,1);
if isfield(q,'directPlan') && numel(q.directPlan.trajectories)==nt && ...
        numel(q.directPlan.trajectories{1}.flatABER)==numel(Pw)
    trajs = q.directPlan.trajectories;
    return
end
% Recompute purely from stored link-budget scalars if post-processing power grid changed
ref = q.directPlan.trajectories{1};
trajs = cell(1,nt);
for t = 1:nt
    cc = c; cc.study.turbulence = T{t,1}; cc.study.atmosphere = T{t,2};
    fading = rp_fading_response(cc,c.metrics.order);
    [glNodes,glWeights] = rp_gauss_legendre(128);
    sig = ref.sigmaEffM;
    dMax = 6.5*sig;
    dNodes = 0.5*(glNodes(:)+1)*dMax;
    dWeights = 0.5*glWeights(:)*dMax.*(dNodes/sig^2).*exp(-0.5*(dNodes/sig).^2);
    sZ = max(q.rxRay(3),1e-6);
    inFov = double(q.psi(:))<=c.study.fovHalfAngleRad;
    kappaCos = mean(max(0,cos(double(q.psi(inFov)))))/sZ;
    P = 10.^fading.logPower(:);
    x = fading.threshold./P; F = fading.cdf(:);
    [~,idx] = min(abs(F-1e-3));
    kappaH = max(1e-3,F(idx)/max(x(idx),realmin));
    kappaB = 2*kappaH/sqrt(2*pi*c.study.snrThreshold);
    b = struct('eta',ref.eta,'kappaCos',kappaCos,'apertureRadiusM',c.rx.apertureRadius, ...
        'pF',q.fovOutageExact,'Pth',fading.threshold,'beamletRadiusM',ref.beamletRadiusM, ...
        'beamletSigmaM',max(1e-4,0.5*ref.beamletRadiusM), ...
        'widthBounds',[ref.focusWidthM,ref.maxReachableWidthM],'sigmaEffM',sig, ...
        'dNodes',dNodes,'dWeights',dWeights,'dTailMass',exp(-0.5*6.5^2), ...
        'fading',fading,'kappaH',kappaH,'kappaB',kappaB);
    fAber = rd_optimal_width(c,b,'flat_top','aber',Pw);
    fOp   = rd_optimal_width(c,b,'flat_top','op',Pw);
    rAber = rd_optimal_width(c,b,'robust','aber',Pw);
    rOp   = rd_optimal_width(c,b,'robust','op',Pw);
    trajs{t} = struct('flatABER',single(fAber.widthM),'flatOP',single(fOp.widthM), ...
        'robustABER',single(rAber.widthM),'robustOP',single(rOp.widthM), ...
        'focusWidthM',ref.focusWidthM,'maxReachableWidthM',ref.maxReachableWidthM, ...
        'beamletRadiusM',ref.beamletRadiusM,'eta',ref.eta,'sigmaEffM',sig);
end
end

function [A,O,M] = metrics(c,E,field,psi,Pw,row)
K = numel(E);
A = zeros(K,numel(Pw)); O = A; M = A;
for k = 1:K
    m = rd_link_metrics(c,E(k).(field),psi,Pw,row{1},row{2});
    A(k,:) = m.aber; O(k,:) = m.op; M(k,:) = m.meanPowerW;
end
end

function cv = assemble(A,O,M,d,ch)
np = size(A,2);
cv = struct('aber',zeros(5,np),'op',zeros(5,np),'meanPowerW',zeros(5,np));
cv.aber(1,:) = d.aber; cv.op(1,:) = d.op; cv.meanPowerW(1,:) = d.meanPowerW;
for s = 2:5
    ia = sub2ind(size(A),ch(s,:,1),1:np);
    io = sub2ind(size(A),ch(s,:,2),1:np);
    cv.aber(s,:) = A(ia); cv.op(s,:) = O(io); cv.meanPowerW(s,:) = M(ia);
end
end
