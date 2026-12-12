function cache = rn_load_dynamic_cache(c)
%RN_LOAD_DYNAMIC_CACHE Load existing RIS_dynamic results, sea motion & condition caches.
%   Read-only coupling with RIS_dynamic:
%     - ris_dynamic.mat         : exact 5 curves & irradiance maps of RIS_dynamic
%     - motion_U*_dir*_seed*.mat: 6-DOF dynamic sea motion records
%     - condition_U*_z*.mat     : exact RX targetXY, Z, psi, pose metadata
assert(isfile(c.dynamicMatFile),'rn:MissingDynamicMat', ...
    'RIS_dynamic result file not found: %s\nRun RIS_dynamic with profile=''%s'' first.', ...
    c.dynamicMatFile,c.profile);
Sdyn = load(c.dynamicMatFile,'R');
Rdyn = Sdyn.R;

zList = c.scene.distancesM;
uList = c.sea.windsMps;
nz = numel(zList);
nw = numel(uList);

conds = cell(nz,nw);
files = cell(nz,nw);
motions = cell(1,nw);
motionFiles = cell(1,nw);

for iw = 1:nw
    mf = fullfile(c.dynamicCacheFolder,sprintf('motion_U%g_dir%g_seed%d.mat', ...
        uList(iw),c.sea.windDirectionDeg,c.ris.seed));
    assert(isfile(mf),'rn:MissingMotionCache', ...
        'RIS_dynamic motion cache not found: %s',mf);
    Sm = load(mf);
    if isfield(Sm,'value'), motions{iw} = Sm.value; else, motions{iw} = Sm; end
    motionFiles{iw} = mf;

    for iz = 1:nz
        f = fullfile(c.dynamicCacheFolder,sprintf('condition_U%g_z%g.mat',uList(iw),zList(iz)));
        assert(isfile(f),'rn:MissingCache', ...
            'RIS_dynamic condition cache not found: %s',f);
        S = load(f);
        if isfield(S,'value'), conds{iz,iw} = S.value; else, conds{iz,iw} = S; end
        files{iz,iw} = f;
    end
end

cache = struct('profile',c.profile,'cacheFolder',c.dynamicCacheFolder, ...
    'dynamicMatFile',c.dynamicMatFile,'Rdyn',Rdyn, ...
    'distancesM',zList,'windsMps',uList,'files',{files},'conds',{conds}, ...
    'motionFiles',{motionFiles},'motions',{motions});
end
