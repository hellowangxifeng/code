function rn_fig_noise_screening(R,figDir)
%RN_FIG_NOISE_SCREENING Standalone analytical exclusion proof for background light & solar glint.
%   Strictly offline radiometric screening (NOT injected into the main optical/link simulation).
S = R.screening;
tbl = S.table;
fig = figure('Visible','off','Color','w','Units','inches','Position',[1 1 11.4 4.5]);
tl = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');

%% (a) Diffuse background shot-noise SNR penalty across filter & electrical bandwidths
ax1 = nexttile(tl,1);
hold(ax1,'on'); grid(ax1,'on'); box(ax1,'on');
set(ax1,'YScale','log','XScale','log','FontName','Arial','FontSize',9.5,'GridAlpha',0.22);

dlam = R.config.noiseScreen.filterBandwidthsNm;
Be = R.config.noiseScreen.elecBandwidthsHz;
cols = [0.00 0.45 0.70; 0.00 0.62 0.45; 0.84 0.37 0.00];
mks = {'o','s','^'};
subBg = tbl(tbl.category=="DiffuseBackground" & contains(tbl.parameters,"Lbg=0.050"),:);
for il = 1:numel(dlam)
    rowMask = contains(subBg.parameters, sprintf('dlam=%gnm,', dlam(il)));
    yBright = max(subBg.snrPenaltyDB(rowMask), 1e-10);
    plot(ax1, Be/1e6, yBright, '-', 'Color',cols(il,:), 'LineWidth',2.0, ...
        'Marker',mks{il}, 'MarkerSize',6, 'MarkerFaceColor',cols(il,:), ...
        'DisplayName',sprintf('\\Delta\\lambda = %g nm (bright sky L_{bg}=0.05)',dlam(il)));
end
yline(ax1, 0.10, '--r', 'Engineering significance (0.10 dB)', 'LineWidth',1.3, ...
    'LabelHorizontalAlignment','left', 'FontSize',8.2, 'HandleVisibility','off');
ylim(ax1,[1e-8 0.5]);
xlabel(ax1,'Electrical Receiver Bandwidth B_e (MHz)','FontWeight','bold');
ylabel(ax1,'Thermal + Shot Noise SNR Penalty (dB)','FontWeight','bold');
title(ax1,'(a) Diffuse Background Light -> Negligible (< 0.0002 dB)','FontSize',10,'FontWeight','bold');
legend(ax1,'Location','southeast','FontSize',8.0);
text(ax1, 13, 3.5e-4, sprintf('Worst case (30 nm, 1 GHz):\n+%.5f dB -> EXCLUDED', ...
    S.highlights.diffuseWorstDB), 'FontSize',8.2, 'BackgroundColor',[1 1 1 0.90], ...
    'EdgeColor',[0.75 0.75 0.75], 'Margin',3);

%% (b) Solar specular glint DC photocurrent vs OOK threshold current I_th
ax2 = nexttile(tl,2);
hold(ax2,'on'); grid(ax2,'on'); box(ax2,'on');
set(ax2,'XScale','log','FontName','Arial','FontSize',9.5,'GridAlpha',0.22);

gt = tbl(tbl.category=="SolarGlint",:);
nG = height(gt);
dcMa = flipud(max(gt.dcCurrentMa, 1e-6));
ratios = flipud(gt.currentToThresholdRatio);
barCols = repmat([0.90 0.55 0.10], nG, 1);
for k = 1:nG
    if ratios(k) < 0.25
        barCols(k,:) = [0.00 0.62 0.45];
    elseif ratios(k) > 1.0
        barCols(k,:) = [0.80 0.25 0.15];
    end
end
hb = barh(ax2, 1:nG, dcMa, 0.58, 'FaceColor','flat', 'EdgeColor','none');
hb.CData = barCols;

IthMa = S.thresholdCurrentMa;
xline(ax2, IthMa, '--r', 'LineWidth',1.5, 'HandleVisibility','off');
text(ax2, IthMa*1.12, nG + 0.60, sprintf('OOK threshold I_{th} = %.3f mA', IthMa), ...
    'Color',[0.75 0.05 0.05], 'FontSize',8.2, 'FontWeight','bold', ...
    'VerticalAlignment','middle', 'HorizontalAlignment','left');

labelsG = { ...
    'AR glass glint (1 nm)', ...
    'AR glass glint (10 nm)', ...
    'Uncoated glass glint (1 nm)', ...
    'Uncoated glass glint (10 nm)', ...
    'Rough sea glint 10% (1 nm)', ...
    'Rough sea glint 10% (10 nm)'};
yticks(ax2, 1:nG);
yticklabels(ax2, fliplr(labelsG));
xlim(ax2,[5e-3 18]);
ylim(ax2,[0.35, nG + 1.0]);
xlabel(ax2,'Glint Photocurrent I_{glint} (mA)  [Shot penalty < 0.0002 dB in all cases]','FontWeight','bold');
title(ax2,'(b) Solar Glint Screening (Mitigated by 1 nm Filter + AR Coating)','FontSize',10,'FontWeight','bold');
for k = 1:nG
    text(ax2, dcMa(k)*1.18, k, sprintf('%.2f\\times I_{th}', ratios(k)), ...
        'FontSize',8.0, 'VerticalAlignment','middle');
end

sgtitle(tl,'Standalone Radiometric Proof: Why Background Light & Solar Glint Are Excluded from Main Optics', ...
    'FontSize',11,'FontWeight','bold');
rn_fig_save(fig, figDir, 'fig3_noise_exclusion_proof');
end
