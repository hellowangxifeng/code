function rn_fig_spots_and_gain(R,figDir)
%RN_FIG_SPOTS_AND_GAIN Physical mechanism & required-power gain comparison:
%   Top row (z = 30 m): 2D receiver-plane irradiance maps for Proposed (Robust ABER/OP),
%     Baseline 1 (Ishida 2025), and Baseline 2 (Salam 2023) showing why Proposed wins.
%   Bottom row: Required P_t (dBm) at ABER = 1e-3 across all 7 schemes at z = 10 & 30 m.
B = R.baselines;
[nz,~] = size(B.cond);
iw = 1;
izMap = find(R.distancesM==30,1);
if isempty(izMap), izMap = nz; end
ceMap = B.cond(izMap,iw);

fig = figure('Visible','off','Color','w','Units','inches','Position',[1 1 12.2 7.8]);
tl = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');

%% Top row: 2D receiver-plane spot maps at z = 30 m
mapsCell = {ceMap.spotMaps.proposed, ceMap.spotMaps.ishida2025, ceMap.spotMaps.salam2023};
mapTitles = { ...
    sprintf('(a) Proposed: Robust ABER/OP\nR_{eq}=%.1f cm, Offset=%.1f cm', ...
        100*ceMap.spotMaps.proposed.eqRadiusM, 100*ceMap.spotMaps.proposed.offsetM), ...
    sprintf('(b) Baseline 1: Ishida et al. (2025)\nR_{eq}=%.1f cm, Offset=%.1f cm (1^\\circ steer + hold)', ...
        100*ceMap.spotMaps.ishida2025.eqRadiusM, 100*ceMap.spotMaps.ishida2025.offsetM), ...
    sprintf('(c) Baseline 2: Salam et al. (2023)\nR_{eq}=%.1f cm, Offset=%.1f cm (tight aim + hold)', ...
        100*ceMap.spotMaps.salam2023.eqRadiusM, 100*ceMap.spotMaps.salam2023.offsetM)};

th = linspace(0,2*pi,120);
sigCm = ceMap.sigmaBaseCm;
winCm = 65;

for k = 1:3
    mp = mapsCell{k};
    ax = nexttile(tl,k);
    xRelCm = 100*(double(mp.x) - ceMap.targetXY(1));
    yRelCm = 100*(double(mp.y) - ceMap.targetXY(2));
    I = double(mp.field);
    Imax = max(I(:));
    Inorm = I / max(Imax, realmin);

    imagesc(ax, xRelCm, yRelCm, Inorm);
    set(ax,'YDir','normal','FontName','Arial','FontSize',9);
    colormap(ax, turbo);
    clim(ax,[0 1]);
    hold(ax,'on'); axis(ax,'equal');
    xlim(ax,[-winCm winCm]); ylim(ax,[-winCm winCm]);

    % Plot RX center (+), 1-sigma & 2-sigma hover circles, and actual spot centroid (o)
    plot(ax, sigCm*cos(th), sigCm*sin(th), '--w', 'LineWidth',1.2);
    plot(ax, 2*sigCm*cos(th), 2*sigCm*sin(th), ':w', 'LineWidth',1.2);
    plot(ax, 0, 0, '+w', 'MarkerSize',10, 'LineWidth',2.0);
    offXY = 100*(mp.centerXY - ceMap.targetXY);
    plot(ax, offXY(1), offXY(2), 'oy', 'MarkerSize',7, 'LineWidth',1.6, 'MarkerFaceColor','none');

    xlabel(ax,'x - x_{RX} (cm)');
    if k==1, ylabel(ax,'y - y_{RX} (cm)'); end
    title(ax, mapTitles{k}, 'FontSize',9.5, 'FontWeight','bold');

    if k==1
        text(ax, -winCm+3, -winCm+4, '+ RX center  |  o Spot center  |  -- 1\sigma, : 2\sigma jitter', ...
            'Color','w', 'FontSize',7.5, 'BackgroundColor',[0 0 0 0.55], 'Margin',2);
    end
end
cb = colorbar(nexttile(tl,3));
cb.Label.String = 'Normalized Irradiance I / I_{max}';
cb.FontSize = 8.5;

%% Bottom row: Required Transmit Power at ABER = 1e-3 across all 7 schemes (z = 10 & 30 m)
axB = nexttile(tl, 4, [1 3]);
hold(axB,'on'); grid(axB,'on'); box(axB,'on');
set(axB,'FontName','Arial','FontSize',9.5,'GridAlpha',0.22);

capDBm = 92;
nS = 7;
if nz >= 2
    izPair = [1, izMap];
else
    izPair = 1;
end
nZ = numel(izPair);
reqRaw = zeros(nS, nZ);
reqPlot = zeros(nS, nZ);
for j = 1:nZ
    r = B.cond(izPair(j),iw).turbulence{1}.requiredABER_dBm;
    reqRaw(:,j) = r(:);
    reqPlot(:,j) = min(r(:), capDBm);
end

% Highlight Proposed column lightly (draw BEFORE bar so bar group order is preserved)
patch(axB, [0.55 1.45 1.45 0.55], [30 30 98 98], [0.00 0.45 0.70], ...
    'FaceAlpha',0.07, 'EdgeColor',[0.00 0.45 0.70], 'LineStyle','--', 'LineWidth',0.9, ...
    'HandleVisibility','off');

hb = bar(axB, 1:nS, reqPlot, 0.72, 'grouped');
barCols = [0.18 0.55 0.80; 0.85 0.37 0.01];
for j = 1:nZ
    hb(j).FaceColor = barCols(j,:);
    hb(j).EdgeColor = 'none';
end

% Value labels & gap annotations
for j = 1:nZ
    xe = hb(j).XEndPoints;
    ye = hb(j).YEndPoints;
    propVal = reqRaw(1,j);
    for s = 1:nS
        if isfinite(reqRaw(s,j))
            if s == 1
                lbl = {sprintf('%.1f', reqRaw(s,j)), '(Best)'};
                colT = [0.00 0.35 0.60];
            else
                lbl = {sprintf('%.1f', reqRaw(s,j)), sprintf('(+%.1f)', reqRaw(s,j)-propVal)};
                colT = [0.15 0.15 0.15];
            end
        else
            lbl = {'>90', '(Floor)'};
            colT = [0.70 0.10 0.10];
        end
        text(axB, xe(s), ye(s)+1.0, lbl, 'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', 'FontSize',7.8, 'FontWeight','bold', 'Color',colT);
    end
end

xticks(axB, 1:nS);
xticklabels(axB, B.schemeShort);
ylabel(axB, 'Required P_t at ABER = 10^{-3} (dBm)', 'FontWeight','bold');
ylim(axB, [30 103]);
legLabels = arrayfun(@(iz) sprintf('z = %g m (U = %g m/s)', ...
    B.cond(iz,iw).distanceM, B.cond(iz,iw).wind), izPair, 'UniformOutput',false);
legend(axB, hb, legLabels, 'Location','northwest', 'FontSize',8.8);
title(axB, '(d) Required Transmit Power Across All 7 Schemes (Lower is Better; Values in Parentheses = Penalty vs Proposed)', ...
    'FontSize',10, 'FontWeight','bold');

sgtitle(tl, sprintf('Physical Spot Mechanism at z = %g m & 7-Scheme Link-Budget Advantage (%s)', ...
    ceMap.distanceM, R.profile), 'FontSize',11.5, 'FontWeight','bold');

rn_fig_save(fig, figDir, 'fig2_spots_and_power_gain');
end
