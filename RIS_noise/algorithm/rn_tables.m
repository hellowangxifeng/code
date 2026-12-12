function rn_tables(R,folder)
%RN_TABLES Write CSV summary tables from ris_noise result struct R.
if ~isfolder(folder), mkdir(folder); end
writetable(R.baselines.summaryTable,fullfile(folder,'baseline_comparison_7curves.csv'));
writetable(R.screening.table,fullfile(folder,'noise_exclusion_proof.csv'));
end
