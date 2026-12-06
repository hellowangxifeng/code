function files = rd_fig_delay(R,o)
%RD_FIG_DELAY Fig9: Pose-prediction RMS attitude error and OP power penalty across latencies.
D = R.delayTable;
winds = unique(D.windMps,'stable');
iwMain = find(winds==o.mainWindMps,1);
if isempty(iwMain), iwMain = 1; end
Dm = D(D.windMps==winds(iwMain),:);

allPredictors = ["hold","cv","ca","ar","vff_ar","harmonic","auto"];
allLabels = {'Hold (no pred.)','Linear CV','Quadratic CA','AR(8)','VFF-RLS-AR','Harmonic','Auto'};
allColors = [0.45 0.45 0.45; 0.05 0.35 0.72; 0.90 0.58 0.04; ...
    0.58 0.22 0.72; 0.85 0.20 0.28; 0.12 0.65 0.68; 0.10 0.56 0.25];
allMarkers = {'s','^','v','d','p','>','o'};
present = ismember(allPredictors,unique(Dm.predictor));
predictors = allPredictors(present);
labels = allLabels(present);
colors = allColors(present,:);
markers = allMarkers(present);
profiles = ["min","nominal","max"];

[fig,layout] = rd_fig_new(1,2,o,3.1,2.6);
h = gobjects(1,numel(predictors));

for panel = 1:2
    ax = nexttile(layout);
    hold(ax,'on');
    for ip = 1:numel(predictors)
        sub = Dm(Dm.predictor==predictors(ip),:);
        x = zeros(1,numel(profiles));
        y = nan(1,numel(profiles));
        for k = 1:numel(profiles)
            row = sub(sub.latencyProfile==profiles(k),:);
            if ~isempty(row)
                x(k) = row.horizonMs(1);
                if panel==1
                    y(k) = row.rmsAngleErrorDeg(1);
                else
                    y(k) = row.powerPenaltyDB(1);
                end
            end
        end
        lw = o.lineWidth;
        if predictors(ip)=="auto", lw = o.winnerLineWidth; end
        h(ip) = plot(ax,x,y,'-','Color',colors(ip,:),'Marker',markers{ip}, ...
            'MarkerSize',5,'LineWidth',lw);
    end
    set(ax,'FontName',o.fontName,'FontSize',o.fontSize,'Box','on');
    grid(ax,'on');
    xlabel(ax,'Prediction horizon h (ms)');
    if panel==1
        ylabel(ax,'RMS attitude error (deg)');
        rd_fig_tag(ax,sprintf('U = %g m/s',winds(iwMain)),o,'northwest');
    else
        ylabel(ax,'\DeltaP_{req} penalty at OP = 10^{-3} (dB)');
        rd_fig_tag(ax,sprintf('z = %g m, U = %g m/s',o.mainDistanceM,winds(iwMain)),o,'northwest');
    end
end
rd_fig_legend(layout,h,labels,o,min(numel(predictors),4));
files = rd_fig_save(fig,'fig9_delay_prediction',o);
end
