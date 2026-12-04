function R = rdl_so3_exp(v)
%RDL_SO3_EXP Rotation matrix of a rotation vector (Rodrigues).
v = v(:);
theta = norm(v);
K = [0 -v(3) v(2); v(3) 0 -v(1); -v(2) v(1) 0];
if theta<1e-12
    R = eye(3)+K;
    return
end
K = K/theta;
R = eye(3)+sin(theta)*K+(1-cos(theta))*(K*K);
end
