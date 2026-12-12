function rn_fig_baselines_main(R,figDir)
%RN_FIG_BASELINES_MAIN 7-curve pure-AWGN ABER & OP comparison:
%   4 RIS_dynamic schemes (Robust ABER/OP, Flat top, Steering-only, Max mean power)
%   vs 3 external published baselines (Ishida 2025, Salam 2023, Nennouche 2026 Direct).
B = R.baselines;
P = B.powerDBm;
[nz,nw] = size(B.cond);
iw = 1; % primary wind speed (U = 3 m/s in smoke; lowest wind in production)

% Pick up to 2 representative distances (z=10m and z=30m if available)
if nz >= 2
    izList = [1, min(nz, find(R.distancesM==30,1))];
    if numel(izList) < 2 || izList(2)==izList(1), izList = [1, nz]; end
else
    izList = 1;
end
ncol = numel(izList);

% Distinct visual styling for all 7 curves
colors = [ ...
    0.00 0.45 0.70; ... % 1. Proposed: Robust ABER/OP (bold deep blue)
    0.00 0.62 0.45; ... % 2. Ours: Flat top (teal)
    0.42 0.32 0.64; ... % 3. Ours: Steering-only (purple)
    0.80 0.47 0.65; ... % 4. Ours: Max mean power (magenta-rose)
    0.90 0.62 0.00; ... % 5. Baseline 1: Ishida 2025 (amber-orange)
    0.84 0.37 0.00; ... % 6. Baseline 2: Salam 2023 (vermilion-red)
    0.35 0.35 0.35];    % 7. No-RIS Direct: Nennouche 2026 (charcoal gray)
lines   = {'-','--','-.',':','-','-','--'};
widths  = [2.6, 1.8, 1.8, 1.9, 2.1, 2.1, 1.6];
markers = {'o','d','^','v','s','p','x'};
filled  = [true, false, false, false, true, true, false];
mkStep  = max(1, round(numel(P)/11));
mkIdx   = 1:mkStep:numel(P);

fig = figure('Visible','off','Color','w','Units','inches','Position',[1 1 5.8*ncol 7.6]);
tl = tiledlayout(fig,2,ncol,'TileSpacing','compact','Padding','compact');
hLeg = gobjects(1,7);

for row = 1:2
    isABER = (row==1);
    metricField = 'aber'; yLbl = 'Average BER (ABER)'; targ = B.targets(1);
    if ~isABER, metricField = 'op'; yLbl = 'Outage Probability (OP)'; targ = B.targets(2); end

    for cIdx = 1:ncol
        iz = izList(cIdx);
        ce = B.cond(iz,iw);
        tb = ce.turbulence{1};
        Y = tb.(metricField);
        req = tb.requiredABER_dBm;
        if ~isABER, req = tb.requiredOP_dBm; end

        ax = nexttile(tl,(row-1)*ncol + cIdx);
        hold(ax,'on'); grid(ax,'on'); box(ax,'on');
        set(ax,'YScale','log','FontName','Arial','FontSize',9.5,'GridAlpha',0.22);

        % Plot baselines first, then user's ablations, then Proposed on top
        plotOrder = [7 6 5 4 3 2 1];
        for s = plotOrder
            yv = max(Y(s,:), 1e-9);
            mfc = 'none';
            if filled(s), mfc = colors(s,:); end
            h = plot(ax, P, yv, 'LineStyle',lines{s}, 'Color',colors(s,:), ...
                'LineWidth',widths(s), 'Marker',markers{s}, 'MarkerIndices',mkIdx, ...
                'MarkerSize',5.2, 'MarkerFaceColor',mfc, 'MarkerEdgeColor',colors(s,:));
            if row==1 && cIdx==1
                hLeg(s) = h;
            end
        end

        yline(ax, targ, '--', sprintf('Target = %.0e',targ), ...
            'Color',[0.25 0.25 0.25], 'LineWidth',1.0, ...
            'LabelHorizontalAlignment','left', 'LabelVerticalAlignment','bottom', ...
            'FontSize',8);

        xlim(ax,[30 90]);
        ylim(ax,[1e-6 1]);
        yticks(ax,10.^(-6:1:0));
        if cIdx==1, ylabel(ax,yLbl,'FontWeight','bold'); end
        if row==2, xlabel(ax,'Transmit Power P_t (dBm)','FontWeight','bold'); end

        tag = char('a' + (row-1)*ncol + (cIdx-1));
        if isABER
            title(ax,sprintf('(%s) ABER | U = %g m/s, z = %g m (%s/%s)', ...
                tag,ce.wind,ce.distanceM,tb.ocean,tb.atmosphere), ...
                'FontSize',10,'FontWeight','bold');
        else
            title(ax,sprintf('(%s) OP | U = %g m/s, z = %g m (%s/%s)', ...
                tag,ce.wind,ce.distanceM,tb.ocean,tb.atmosphere), ...
                'FontSize',10,'FontWeight','bold');
        end

        % Compact gain summary box on bottom-left of each panel (clear empty area)
        gB1 = req(5) - req(1);
        gB2 = req(6) - req(1);
        gSt = req(3) - req(1);
        txtB2 = sprintf('+%.1f dB', gB2);
        if ~isfinite(gB2), txtB2 = '>40 dB (floor)'; end
        noteStr = sprintf(['Proposed: %.1f dBm\n' ...
            'vs B1 (Ishida 25): +%.1f dB\n' ...
            'vs B2 (Salam 23):  %s\n' ...
            'vs Steering-only:  +%.1f dB'], ...
            req(1), gB1, txtB2, gSt);
        text(ax, 31.2, 2.2e-6, noteStr, 'FontSize',7.8, 'FontName','Arial', ...
            'VerticalAlignment','bottom', 'HorizontalAlignment','left', ...
            'BackgroundColor',[1 1 1 0.90], 'EdgeColor',[0.75 0.75 0.75], 'Margin',3);
    end
end

lg = legend(hLeg, B.schemeLabels, 'Orientation','horizontal', 'NumColumns',2, ...
    'FontSize',8.5, 'Box','on');
lg.Layout.Tile = 'north';

sgtitle(tl, sprintf(['7-Curve Comparison on Dynamic Sea (Pure AWGN + EGG\\timesGG, %s): ' ...
    '4 RIS\\_dynamic Schemes vs 3 Independent Published Baselines'], R.profile), ...
    'FontSize',11.5,'FontWeight','bold');

rn_fig_save(fig, figDir, 'fig1_all7_aber_op_compare');
end
