function [J,x0,info] = rdl_jacobian(c,R,p,z,b)
%RDL_JACOBIAN Spot shift on the RX plane per unit pose error of the RIS.
%   [J,x0] = rdl_jacobian(c,R,p,z)      gradient aimed at c.geometry.exitQ
%   [J,x0] = rdl_jacobian(c,R,p,z,b)    given board-local gradient b (1x2)
%   Carrier model of the power-weighted tile centroid (RIS_phase eq. 46-47
%   without the glass layers): water direction d_in (TX axis, fixed while
%   the LC program is active), board-local exit tangent q = n_w (R^T d_in)_xy + b,
%   exit point e = p + R [0;0;h_top], straight line to the plane
%   Z = p_z + h_top + z. b is designed for the PREDICTED pose (R, p); the
%   true pose is R exp([da]x), p + dp. Columns of J (2x6):
%       [dp_x dp_y dp_z da_x da_y da_z]   (m and rad, body-frame da)
%   which is the order of the rdl_backtest error vector. Central
%   differences, step 1e-6.
nW = c.optics.nWater; nA = c.optics.nAir;
inc = c.geometry.incidenceDeg; az = c.geometry.azimuthDeg;
dIn = [sind(inc)*cosd(az);sind(inc)*sind(az);cosd(inc)];
Z = p(3)+c.geometry.topOffsetM+z;
if nargin<5 || isempty(b)
    % Keep the world exit direction of the calm design: q = exitQ on a level board.
    q = c.geometry.exitQ(:);
    dWorld = [q;sqrt(nA^2-sum(q.^2))]/nA;
    local = R.'*dWorld;
    b = nA*local(1:2)-nW*[eye(2),zeros(2,1)]*(R.'*dIn);
end
b = b(:);
land = @(Rv,pv) landing(Rv,pv,dIn,b,Z,nW,nA,c.geometry.topOffsetM);
x0 = land(R,p);
J = zeros(2,6);
step = 1e-6;
for k = 1:3
    e = zeros(3,1); e(k) = step;
    J(:,k) = (land(R,p+e)-land(R,p-e))/(2*step);
    J(:,3+k) = (land(R*rdl_so3_exp(e),p)-land(R*rdl_so3_exp(-e),p))/(2*step);
end
info = struct('gradient',b.','planeZ',Z,'incidentDirection',dIn.');
end

function x = landing(R,p,dIn,b,Z,nW,nA,top)
local = R.'*dIn;
q = nW*local(1:2)+b;
assert(sum(q.^2)<nA^2,'rdl:Evanescent','The exit direction is evanescent.');
d = R*[q;sqrt(nA^2-sum(q.^2))]/nA;
e = p+R*[0;0;top];
x = e(1:2)+(Z-e(3))/d(3)*d(1:2);
end
