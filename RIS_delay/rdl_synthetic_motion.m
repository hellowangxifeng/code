function m = rdl_synthetic_motion(c,wind)
%RDL_SYNTHETIC_MOTION Harmonic stand-in for the RIS_float record (tests, no sea_wave).
%   Each DOF is a sum of 200 random-phase harmonics of a JONSWAP-shaped
%   spectrum with Pierson-Moskowitz peak period Tp = 2 pi U/(0.877 g) and
%   Hs = 0.21 U^2/g. Standard deviations: heave and horizontal orbit Hs/4,
%   tilt (roll, pitch) 2 + 0.25 U deg, yaw 2 deg. Only the time scales
%   matter for the predictors; use rdl_motion for the physical record.
g = 9.81;
Tp = 2*pi*wind/(0.877*g);
Hs = 0.21*wind^2/g;
fp = 1/Tp;
f = linspace(0.5*fp,4*fp,200);
S = f.^-5.*exp(-1.25*(fp./f).^4).*3.3.^exp(-(f-fp).^2./(2*(0.08*fp)^2));
t = 0:c.motion.dt:c.motion.duration;
stream = RandStream('mt19937ar','Seed',c.seed+round(10*wind));
sigma = [Hs/4 Hs/4 Hs/4 deg2rad(2+0.25*wind)*[1 1] deg2rad(2)];
X = zeros(6,numel(t));
for j = 1:6
    phase = 2*pi*rand(stream,1,numel(f));
    x = sqrt(S)*cos(2*pi*f.'*t+phase.');
    X(j,:) = sigma(j)*x/std(x);
end
R = zeros(3,3,numel(t));
for k = 1:numel(t)
    R(:,:,k) = rdl_so3_exp(X(4:6,k));
end
m = struct('t',t,'R',R,'p',X(1:3,:),'source','synthetic','wind',wind);
end
