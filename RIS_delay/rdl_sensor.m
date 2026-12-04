function meas = rdl_sensor(c,m)
%RDL_SENSOR Noisy pose samples of a motion record at the sensor rate.
%   meas = rdl_sensor(c,m): meas.t (1xN), meas.p (3xN), meas.R (3x3xN),
%   true pose + c.sensor noise (position per axis, attitude as a small
%   body rotation per axis). The acquisition LATENCY is not applied here;
%   it is part of the prediction horizon (rdl_latency).
t = m.t(1):1/c.sensor.rateHz:m.t(end);
truth = rdl_pose_at(m,t);
stream = RandStream('mt19937ar','Seed',c.seed);
n = numel(t);
p = truth.p+c.sensor.positionNoiseM*randn(stream,3,n);
noise = deg2rad(c.sensor.angleNoiseDeg)*randn(stream,3,n);
R = truth.R;
for k = 1:n
    R(:,:,k) = R(:,:,k)*rdl_so3_exp(noise(:,k));
end
meas = struct('t',t,'p',p,'R',R);
end
