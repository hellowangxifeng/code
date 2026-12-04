function v = rdl_so3_log(R)
%RDL_SO3_LOG Rotation vector of a rotation matrix (inverse of rdl_so3_exp).
cosine = max(-1,min(1,(trace(R)-1)/2));
theta = acos(cosine);
w = [R(3,2)-R(2,3); R(1,3)-R(3,1); R(2,1)-R(1,2)]/2;
if theta<1e-8
    v = w;
elseif pi-theta<1e-6
    % Near pi: axis from the symmetric part, sign from the largest component.
    [~,j] = max(diag(R));
    axis = (R(:,j)+(j==(1:3)).')/sqrt(2*(1+R(j,j)));
    v = theta*axis;
else
    v = theta/sin(theta)*w;
end
end
