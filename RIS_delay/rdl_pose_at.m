function pose = rdl_pose_at(m,tq)
%RDL_POSE_AT True pose of a motion record at arbitrary instants.
%   pose = rdl_pose_at(m,tq): pose.R (3x3xQ) by geodesic interpolation
%   between neighbouring samples, pose.p (3xQ) by pchip.
tq = tq(:).';
t = m.t(:).';
k = discretize(tq,t);
k(tq>=t(end)) = numel(t)-1;
assert(all(isfinite(k)),'rdl:Range','Query time outside the motion record.');
s = (tq-t(k))./(t(k+1)-t(k));
R = zeros(3,3,numel(tq));
for j = 1:numel(tq)
    Ra = m.R(:,:,k(j));
    R(:,:,j) = Ra*rdl_so3_exp(s(j)*rdl_so3_log(Ra.'*m.R(:,:,k(j)+1)));
end
pose = struct('t',tq,'R',R,'p',interp1(t.',m.p.',tq.','pchip').');
end
