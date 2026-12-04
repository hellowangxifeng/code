function choice = rd_select(family,widths,feasible,policy,design,traj)
%RD_SELECT Map continuous pre-parameter optimal widths w*(P_t) to synthesized RIS programs.
%   choice = rd_select(family,widths,feasible,policy,design,traj)
%   Notice that post-field ABER/OP matrices DO NOT enter this function: every
%   scheme's phase program is determined purely from pre-field SNR and link-
%   budget parameters (RD_LINK_BUDGET -> RD_OPTIMAL_WIDTH, Requirement 1):
%     Scheme 1 : Direct (0, no RIS design)
%     Scheme 2 : Steering-only
%     Scheme 3 : Flat top      -> width closest to w*_flat(P_t)
%     Scheme 4 : Robust ABER/OP -> width closest to w*_robust(P_t)
%     Scheme 5 : Max mean power -> minimum-width focusing limit w_min
np = numel(traj.flatABER);
widths = double(widths(:));
steer = find(family=="steering",1);
flat = pool(family=="flat_top",feasible);
robust = pool(family=="robust",feasible);
shaped = pool(ismember(family,["flat_top","robust"]),feasible);

choice = zeros(5,np,2);
choice(2,:,:) = steer;
choice(3,:,1) = nearestWidth(widths,flat,double(traj.flatABER(:).'));
choice(3,:,2) = nearestWidth(widths,flat,double(traj.flatOP(:).'));
choice(4,:,1) = nearestWidth(widths,robust,double(traj.robustABER(:).'));
choice(4,:,2) = nearestWidth(widths,robust,double(traj.robustOP(:).'));
focusId = nearestWidth(widths,shaped,double(traj.focusWidthM));
choice(5,:,1) = focusId;
choice(5,:,2) = focusId;

if strcmp(policy,'design_power')
    choice = repmat(choice(:,design,:),1,np,1);
end
end

function allowed = pool(member,feasible)
allowed = member(:) & feasible(:);
if ~any(allowed), allowed = member(:); end
assert(any(allowed),'rd:Pool','A design family has no synthesized program.');
end

function ids = nearestWidth(widths,allowed,targetWidths)
idxAllowed = find(allowed);
wAllowed = widths(idxAllowed);
[~,bestLocal] = min(abs(wAllowed-targetWidths),[],1);
ids = idxAllowed(bestLocal).';
end
