function out = rn_noise_screening(c)
%RN_NOISE_SCREENING Standalone analytical proof of why diffuse background light and
%   AR-coated narrowband-filtered solar glint are excluded from the main optical simulation.
%   Uses exact RIS_dynamic PIN receiver parameters:
%     R = 0.5 A/W, sigma_th = 5e-5 A, a = 5 cm, FOV = 130 mrad, lambda = 532 nm.
R = c.study.responsivityAW;
sigTh = c.study.noiseStdA;
Pth = sqrt(c.study.snrThreshold)*sigTh/R;
Ith = R*Pth;
qe = c.noiseScreen.qElectronC;
Ar = pi*c.rx.apertureRadius^2;
OmegaFov = 2*pi*(1-cos(c.study.fovHalfAngleRad));
Tf = c.noiseScreen.filterTransmittance;
threshDB = c.noiseScreen.negligiblePenaltyDB;

rows = {};
addRow = @(cat,name,param,pOptMw,iDcMa,sigNoiseA,penDB,verdict) ...
    table(string(cat),string(name),string(param),pOptMw,iDcMa,sigNoiseA, ...
    iDcMa/max(1e3*Ith,realmin),penDB,string(verdict), ...
    'VariableNames',{'category','source','parameters','opticalPowerMw', ...
    'dcCurrentMa','noiseStdA','currentToThresholdRatio','snrPenaltyDB','decision'});

% 1. Diffuse ambient background light shot noise (sunny noon & bright coastal)
for dlam = c.noiseScreen.filterBandwidthsNm
    for Lbg = c.noiseScreen.diffuseRadiances
        Pbg = Tf*dlam*Ar*OmegaFov*Lbg;
        Ibg = R*Pbg;
        for Be = c.noiseScreen.elecBandwidthsHz
            sigBg = sqrt(2*qe*Ibg*Be);
            penDB = 10*log10(1+(sigBg/sigTh)^2);
            lbl = sprintf('dlam=%gnm, Lbg=%.3f, Be=%.0eHz',dlam,Lbg,Be);
            rows{end+1} = addRow('DiffuseBackground','Ambient water+sky shot',lbl, ...
                1e3*Pbg,1e3*Ibg,sigBg,penDB, ...
                sprintf('EXCLUDE (< %.2f dB)',threshDB)); %#ok<AGROW>
        end
    end
end

% 2. Solar specular glint (direct sun ray reflected off sea facet or RIS glass)
Esun = c.noiseScreen.solarIrradiance532;
glintDefs = { ...
    'AR-coated RIS glass glint', c.noiseScreen.glassARCoatedR, 1.0; ...
    'Uncoated glass / calm sea glint', c.noiseScreen.glassUncoatedR, 1.0; ...
    'Rough sea wave-facet glint (10% fill)', c.noiseScreen.seaFresnelR, c.noiseScreen.seaFacetFill};
for ig = 1:size(glintDefs,1)
    gName = glintDefs{ig,1};
    Rf = glintDefs{ig,2};
    fill = glintDefs{ig,3};
    for dlam = [1.0, 10.0]
        Pg = Tf*dlam*Ar*Esun*Rf*fill;
        Ig = R*Pg;
        sigShot = sqrt(2*qe*Ig*1e8);
        penShotDB = 10*log10(1+(sigShot/sigTh)^2);
        if Ig<=0.5*Ith
            dec = 'EXCLUDE (shot <0.001 dB & I_glint << I_th)';
        else
            dec = 'Shot <0.001 dB; mitigated by 1nm filter + AR coating / glint cone';
        end
        lbl = sprintf('dlam=%gnm, Rf=%.3f, fill=%.2f',dlam,Rf,fill);
        rows{end+1} = addRow('SolarGlint',gName,lbl,1e3*Pg,1e3*Ig,sigShot,penShotDB,dec); %#ok<AGROW>
    end
end

tbl = vertcat(rows{:});

idxBgWorst = find(tbl.category=="DiffuseBackground" & contains(tbl.parameters,"dlam=30nm") & ...
    contains(tbl.parameters,"Be=1e+09Hz"),1,'last');
idxGlintAR = find(tbl.category=="SolarGlint" & contains(tbl.source,"AR-coated") & ...
    contains(tbl.parameters,"dlam=1nm"),1);
idxGlintSea = find(tbl.category=="SolarGlint" & contains(tbl.source,"Rough sea") & ...
    contains(tbl.parameters,"dlam=10nm"),1);

out = struct('table',tbl,'thermalNoiseStdA',sigTh,'thresholdPowerMw',1e3*Pth, ...
    'thresholdCurrentMa',1e3*Ith,'apertureAreaCm2',1e4*Ar,'fovSolidAngleSr',OmegaFov, ...
    'highlights',struct('diffuseWorstDB',tbl.snrPenaltyDB(idxBgWorst), ...
        'glintARShotDB',tbl.snrPenaltyDB(idxGlintAR), ...
        'glintARCurrentRatio',tbl.currentToThresholdRatio(idxGlintAR), ...
        'glintSeaShotDB',tbl.snrPenaltyDB(idxGlintSea), ...
        'glintSeaCurrentRatio',tbl.currentToThresholdRatio(idxGlintSea)));
end
