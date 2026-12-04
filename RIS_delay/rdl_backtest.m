function bt = rdl_backtest(c,m,horizonsS,methods)
%RDL_BACKTEST Prediction error of each method and horizon on a motion record.
%   bt = rdl_backtest(c,m,horizonsS,methods)
%   m        motion record (rdl_motion): m.t, m.R, m.p
%   horizonsS prediction horizons (s), e.g. [rdl_latency(c).horizonS]
%   methods  cell array of rdl_predict methods
%   The sensor stream is rdl_sensor(c,m). At every instant t_k (from
%   c.backtest.startS, step c.backtest.strideS) only samples with t <= t_k
%   are used to predict the pose at t_k + h, which is compared with the
%   TRUE pose. Errors use the convention of rdl_jacobian:
%       e = [p_pred - p_true ; log(R_true^T R_pred)]      (6x1, m and rad)
%   Output (methods x horizons): rmsAngleDeg, rmsPositionM, cov (6x6xMxH),
%   mean (6xMxH), plus rateCov (6x6), the covariance of the true pose rate
%   [dp/dt; omega_body] used for the in-window drift (rdl_effective_jitter).
meas = rdl_sensor(c,m);
keep = max([c.predict.arWindowS,c.predict.harmonicWindowS,c.predict.autoWindowS])+1;
instants = m.t(1)+c.backtest.startS:c.backtest.strideS:m.t(end)-max(horizonsS)-0.05;
nm = numel(methods); nh = numel(horizonsS); nk = numel(instants);
E = nan(6,nk,nm,nh);
rate = zeros(6,nk);
for k = 1:nk
    i = find(meas.t<=instants(k),1,'last');
    use = find(meas.t>=meas.t(i)-keep,1,'first'):i;
    hist = struct('t',meas.t(use),'p',meas.p(:,use),'R',meas.R(:,:,use));
    for j = 1:nh
        tTarget = meas.t(i)+horizonsS(j);
        truth = rdl_pose_at(m,tTarget);
        for q = 1:nm
            pred = rdl_predict(c,hist,tTarget,methods{q});
            E(:,k,q,j) = [pred.p-truth.p;rdl_so3_log(truth.R.'*pred.R)];
        end
    end
    step = 1e-3;
    a = rdl_pose_at(m,meas.t(i)-step); b = rdl_pose_at(m,meas.t(i)+step);
    rate(:,k) = [(b.p-a.p);rdl_so3_log(a.R.'*b.R)]/(2*step);
end
bt = struct('methods',{methods},'horizonsS',horizonsS,'instants',instants, ...
    'rmsAngleDeg',zeros(nm,nh),'rmsPositionM',zeros(nm,nh), ...
    'cov',zeros(6,6,nm,nh),'mean',zeros(6,nm,nh),'rateCov',cov(rate.'), ...
    'errors',E,'source',m.source,'wind',m.wind);
for q = 1:nm
    for j = 1:nh
        e = E(:,:,q,j);
        bt.rmsAngleDeg(q,j) = rad2deg(sqrt(mean(sum(e(4:6,:).^2,1))));
        bt.rmsPositionM(q,j) = sqrt(mean(sum(e(1:3,:).^2,1)));
        bt.mean(:,q,j) = mean(e,2);
        bt.cov(:,:,q,j) = (e*e.')/nk;      % second moment: bias counts as error
    end
end
end
