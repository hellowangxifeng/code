function out = rd_salam_hold_gains(c,q,eSteer,samples,covHold)
%RD_SALAM_HOLD_GAINS Evaluate uniform-steering OIRS (Salam et al., 2023) without pose prediction.
%   out = rd_salam_hold_gains(c,q,eSteer,samples,covHold)
%   Re-evaluates both the complex-field irradiance map (eSteer.mapField) and
%   the independent Monte Carlo irradiance map (eSteer.mapMC) of the
%   uniform-steering candidate under the full no-prediction ('hold')
%   effective jitter covariance:
%       covHold = sigma_p^2 I_2 + J * Sigma_pred,hold * J' + (T_u^2 / 12) J * Sigma_rate * J'.
%   Uses the exact 4x16 tilted-disk Gauss-Legendre aperture quadrature of
%   rp_aperture_channel so field and MC channel gains remain strictly aligned.
covHold = 0.5*(covHold+covHold.');
[V,D] = eig(covHold);
L = V*diag(sqrt(max(diag(D),0)))*V.';

ray = q.rxRay(:).';
e1 = cross([0 1 0],ray); e1 = e1/norm(e1);
e2 = cross(ray,e1);

jitter = samples.positionNormal*L.';
errors = c.study.angleBiasRad+c.study.angleSigmaRad*samples.angleNormal;
psi = vecnorm(errors,2,2);
tangent = errors./max(psi,realmin);
axis = tangent(:,1).*e2-tangent(:,2).*e1;
cosine = cos(psi);
sine = sin(psi);
u = cosine.*e1+sine.*cross(axis,repmat(e1,samples.n,1),2)+ ...
    (1-cosine).*sum(axis.*e1,2).*axis;
v = cosine.*e2+sine.*cross(axis,repmat(e2,samples.n,1),2)+ ...
    (1-cosine).*sum(axis.*e2,2).*axis;

radialOrder = 4;
azimuthCount = 16;
[nodes,weights] = rp_gauss_legendre(radialOrder);
radius = c.rx.apertureRadius*sqrt((nodes+1)/2);
weights = weights/2;
azimuth = 2*pi*((1:azimuthCount)-0.5)/azimuthCount;

base = q.targetXY(:).'+jitter;
capField = zeros(samples.n,1);
capMC = zeros(samples.n,1);
outside = zeros(samples.n,1);
IField = double(eSteer.mapField);
IMC = double(eSteer.mapMC);

for k = 1:numel(radius)
    wk = weights(k)/azimuthCount;
    for j = 1:azimuthCount
        disk = radius(k)*(cos(azimuth(j))*u+sin(azimuth(j))*v);
        xy = base+disk(:,1:2)-disk(:,3)*ray(1:2)/ray(3);
        capField = capField+interp2(eSteer.x,eSteer.y,IField,xy(:,1),xy(:,2),'linear',0)*wk;
        capMC = capMC+interp2(eSteer.x,eSteer.y,IMC,xy(:,1),xy(:,2),'linear',0)*wk;
        outside = outside+double(xy(:,1)<eSteer.x(1) | xy(:,1)>eSteer.x(end) | ...
            xy(:,2)<eSteer.y(1) | xy(:,2)>eSteer.y(end))*wk;
    end
end

projected = max(0,cosine)/ray(3);
scale = pi*c.rx.apertureRadius^2.*projected/c.source.power;
out = struct( ...
    'gainField',single(capField.*scale), ...
    'gainMC',single(capMC.*scale), ...
    'outsideMapFraction',mean(outside), ...
    'sigmaHoldIsoM',sqrt(max(0,0.5*trace(covHold))), ...
    'covHold',covHold);
end
