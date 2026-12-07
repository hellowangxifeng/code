function files = rd_fig_onedrive(T,o)
%RD_FIG_ONEDRIVE Fig10 / Fig10b: External OneDrive tank validation (Operative vs Extreme).
%   Left panel: RMS attitude prediction error vs latency horizon on Extreme (100-yr) case.
%   Right panel: OP = 1e-3 power penalty across Operative & Extreme records at nominal latency.

allPredictors = ["hold","cv","ca","ar","vff_ar","harmonic","auto"];
allLabels = {'Hold','CV','CA','AR(8)','VFF-RLS-AR','Harmonic','Auto'};
allColors = [0.45 0.45 0.45; 0.05 0.35 0.72; 0.90 0.58 0.04; ...
    0.58 0.22 0.72; 0.85 0.20 0.28; 0.12 0.65 0.68; 0.10 0.56 0.25];
allMarkers = {'s','^','v','d','p','>','o'};
present = ismember(allPredictors,unique(T.predictor));
predictors = allPredictors(present);
labels = allLabels(present);
colors = allColors(present,:);
markers = allMarkers(present);
profiles = ["min","nominal","max"];

scaleMode = "prototype";
if isfield(o,'scaleMode') && ~isempty(o.scaleMode)
    scaleMode = string(o.scaleMode);
elseif ismember('scaleMode',T.Properties.VariableNames)
    scaleMode = string(T.scaleMode(1));
end
scaleRatio = 96;
if isfield(o,'scaleRatio') && ~isempty(o.scaleRatio)
    scaleRatio = o.scaleRatio;
end
figName = 'fig10_onedrive_validation';
if isfield(o,'figureName') && ~isempty(o.figureName)
    figName = char(o.figureName);
end

cases = unique(T.caseLabel,'stable');
exMask = T.regime=="extreme";
if any(exMask)
    exCase = T.caseLabel(find(exMask,1,'first'));
else
    exCase = cases(end);
end

[fig,layout] = rd_fig_new(1,2,o,3.3,2.8);
h = gobjects(1,numel(predictors));

% Panel 1: Extreme-wave RMS attitude error vs horizon
ax1 = nexttile(layout);
hold(ax1,'on');
Te = T(T.caseLabel==exCase,:);
for ip = 1:numel(predictors)
    sub = Te(Te.predictor==predictors(ip),:);
    x = zeros(1,numel(profiles));
    y = nan(1,numel(profiles));
    for k = 1:numel(profiles)
        row = sub(sub.latencyProfile==profiles(k),:);
        if ~isempty(row)
            x(k) = row.horizonMs(1);
            y(k) = row.rmsAngleErrorDeg(1);
        end
    end
    lw = o.lineWidth;
    if predictors(ip)=="vff_ar" || predictors(ip)=="auto", lw = o.winnerLineWidth; end
    h(ip) = plot(ax1,x,y,'-','Color',colors(ip,:),'Marker',markers{ip}, ...
        'MarkerSize',5,'LineWidth',lw);
end
set(ax1,'FontName',o.fontName,'FontSize',o.fontSize,'Box','on');
grid(ax1,'on');
yl1 = ylim(ax1);
ylim(ax1,[0 max(yl1(2)*1.18,1e-3)]);
xlabel(ax1,'Prediction horizon h (ms)');
ylabel(ax1,'RMS attitude error (deg)');
if scaleMode=="prototype"
    tag1 = sprintf('%s\nPrototype (1:%g Froude)',char(exCase),scaleRatio);
    tag2 = sprintf('Prototype (1:%g Froude)\nh = 42.0 ms, z = %g m',scaleRatio,o.distanceM);
else
    tag1 = sprintf('%s\nModel stress (%.1fx accel.)',char(exCase),sqrt(scaleRatio));
    tag2 = sprintf('Model stress (h_{eq}=0.41 s)\nh = 42.0 ms, z = %g m',o.distanceM);
end
rd_fig_tag(ax1,tag1,o,'northwest');

% Panel 2: Nominal-latency OP=1e-3 power penalty across Operative & Extreme records
ax2 = nexttile(layout);
hold(ax2,'on');
Tn = T(T.latencyProfile=="nominal",:);
xc = 1:numel(cases);
for ip = 1:numel(predictors)
    y = nan(1,numel(cases));
    for ic = 1:numel(cases)
        row = Tn(Tn.caseLabel==cases(ic) & Tn.predictor==predictors(ip),:);
        if ~isempty(row)
            y(ic) = row.powerPenaltyDB(1);
        end
    end
    lw = o.lineWidth;
    if predictors(ip)=="vff_ar" || predictors(ip)=="auto", lw = o.winnerLineWidth; end
    plot(ax2,xc,y,'-','Color',colors(ip,:),'Marker',markers{ip}, ...
        'MarkerSize',5,'LineWidth',lw);
end
set(ax2,'FontName',o.fontName,'FontSize',o.fontSize,'Box','on', ...
    'XTick',xc,'XTickLabel',cellstr(cases),'XTickLabelRotation',20);
grid(ax2,'on');
yl2 = ylim(ax2);
ylim(ax2,[0 max(yl2(2)*1.24,1e-3)]);
ylabel(ax2,'\DeltaP_{req} penalty at OP = 10^{-3} (dB)');
rd_fig_tag(ax2,tag2,o,'northwest');

rd_fig_legend(layout,h,labels,o,min(numel(predictors),4));
files = rd_fig_save(fig,figName,o);
end
