function rd_tables(R,folder)
%RD_TABLES Export CSV tables of RIS designs, validation, rankings, curves, service region & benchmarks.
%   designs.csv          synthesized RIS programs, spot stats, 99.9% tile count & synthesis time
%   validation.csv       selected programs at design power: complex field vs MC
%   ranking.csv          required P_t to reach ABER / OP targets, winners
%   curves.csv           five scheme curves of the main fading row
%   service_region.csv   RX applicability solid angle, cone half-angle & plane area per (U, z)
%   delay_summary.csv    pose-prediction errors, effective jitter & power penalty per predictor
%   route_comparison.csv Route A (99.9% vs 1600 tiles) vs Route B runtime & P_req accuracy
writetable(R.candidateTable,fullfile(folder,'designs.csv'));
writetable(R.validationTable,fullfile(folder,'validation.csv'));
writetable(R.rankTable,fullfile(folder,'ranking.csv'));
if isfield(R,'serviceRegion') && isfield(R.serviceRegion,'summaryTable')
    writetable(R.serviceRegion.summaryTable,fullfile(folder,'service_region.csv'));
end
if isfield(R,'comparison')
    if isfield(R.comparison,'delayTable')
        writetable(R.comparison.delayTable,fullfile(folder,'delay_summary.csv'));
    end
    if isfield(R.comparison,'routeTable')
        writetable(R.comparison.routeTable,fullfile(folder,'route_comparison.csv'));
    end
end

[nz,nw] = size(R.cond);
P = R.powerDBm(:);
np = numel(P);
parts = cell(nz,nw);
for iw = 1:nw
    for iz = 1:nz
        q = R.cond(iz,iw);
        cv = q.curves{1};
        mc = q.mcCurves;
        ch = double(q.choice{1});
        block = cell(5,1);
        for s = 1:5
            block{s} = table(repmat(q.wind,np,1),repmat(q.distanceM,np,1),repmat(s,np,1), ...
                repmat(string(R.schemeNames{s}),np,1),P,cv.aber(s,:).',cv.op(s,:).', ...
                cv.meanPowerW(s,:).',mc.aber(s,:).',mc.op(s,:).',ch(s,:,1).',ch(s,:,2).', ...
                'VariableNames',{'windMps','distanceM','scheme','schemeName','transmitDBm', ...
                'aber','op','meanReceivedPowerW','aberMC','opMC','designForABER','designForOP'});
        end
        parts{iz,iw} = vertcat(block{:});
    end
end
writetable(vertcat(parts{:}),fullfile(folder,'curves.csv'));
end
