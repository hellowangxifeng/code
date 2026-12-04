function [q0,bounds] = rd_rx_direction(c,base)
%RD_RX_DIRECTION Board-local exit direction and reachable cone of the 99.9%-covered tiles.
%   [q0,bounds] = rd_rx_direction(c,base)
%   Every active tile m in base (the minimal tile set covering 99.9% of the
%   incident spot, RD_ACTIVE_TILES) can emit q = q_in,m + b with |b_d| <= B
%   (B = n_a sin 15.414 deg). The unsaturated direction-cosine box reachable
%   by all covered tiles is therefore the intersection
%     l_d = max_m (q_in,m,d - B),   h_d = min_m (q_in,m,d + B).
%   Depending on c.rx.coneAnchor ('edge' default, or 'center' for all-time
%   wave robustness), q0 is placed either carrierMargin inside the normal-ward
%   edge or at the cone centre (clamped within sin 60 deg).
bound = c.optics.nAir*sind(floor(c.device.maxAngleDeg/c.device.angleStepDeg)*c.device.angleStepDeg);
lo = max(base.qInAtReference-bound,[],1);
hi = min(base.qInAtReference+bound,[],1);
assert(all(lo<=hi),'rd:Reach', ...
    'No direction is simultaneously reachable by the %.1f%% spot-covered tiles.', ...
    100*base.coverageFraction);

anchor = 'edge';
if isfield(c.rx,'coneAnchor') && ~isempty(c.rx.coneAnchor)
    anchor = c.rx.coneAnchor;
end
q0 = zeros(1,2);
switch anchor
    case 'edge'
        for d = 1:2
            q0(d) = min(hi(d),max(lo(d),0));
            step = min(c.rx.carrierMargin,(hi(d)-lo(d))/2);
            if q0(d)==lo(d) && lo(d)>0
                q0(d) = q0(d)+step;
            elseif q0(d)==hi(d) && hi(d)<0
                q0(d) = q0(d)-step;
            end
        end
    case 'center'
        qMax = c.optics.nAir*sind(60);
        loUse = max(lo,-qMax);
        hiUse = min(hi,qMax);
        use = loUse<=hiUse;
        q0(use) = 0.5*(loUse(use)+hiUse(use));
        q0(~use) = 0.5*(lo(~use)+hi(~use));
        if norm(q0)>qMax
            q0 = q0*(qMax/norm(q0));
            q0 = min(hi,max(lo,q0));
        end
    otherwise
        error('rd:ConeAnchor','Unknown c.rx.coneAnchor "%s" (use ''edge'' or ''center'').',anchor);
end
assert(sum(q0.^2)<c.optics.nAir^2,'rd:Reach','The receiver direction is evanescent in air.');
bounds = struct('lo',lo,'hi',hi,'bound',bound,'span',hi-lo,'anchor',anchor);
end
