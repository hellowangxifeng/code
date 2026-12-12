function rn_fig_save(fig,folder,name)
%RN_FIG_SAVE Export publication-grade PNG (300 dpi) and FIG, then close invisible figure.
if ~isfolder(folder), mkdir(folder); end
exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',300);
savefig(fig,fullfile(folder,[name '.fig']));
close(fig);
end
