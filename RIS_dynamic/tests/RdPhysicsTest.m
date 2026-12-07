classdef RdPhysicsTest < matlab.unittest.TestCase
    %RDPHYSICSTEST Fast physics, bookkeeping and v5 algorithm checks of RIS_dynamic (19 tests).
    %   r = runtests('tests/RdPhysicsTest.m'); table(r)
    properties
        c
    end

    methods (TestClassSetup)
        function setup(tc)
            here = fileparts(fileparts(mfilename('fullpath')));
            addpath(fullfile(here,'algorithm'),fullfile(here,'plots'));
            rd_setup();
            tc.c = rd_config('smoke');
        end
    end

    methods (Test)
        function parallelBeamCapture(tc)
            c = tc.c;
            theta = deg2rad(30);
            d = [sin(theta) 0 cos(theta)];
            [pk,Ih] = uniformBeam(d,1e-3,0.15);
            rx = rd_receiver(c,[0 0 5]-5/d(3)*d,[0 0],5,zeroSamples(4),pointingFree(c,0.1));
            gain = rd_capture(c,pk,rx);
            expected = Ih*pi*c.rx.apertureRadius^2/d(3)/c.source.power;
            tc.verifyEqual(gain,repmat(expected,4,1),'RelTol',0.01);
        end

        function perRayFovRejectsOffAxisLight(tc)
            c = tc.c;
            d = [sin(0.2) 0 cos(0.2)];
            pk = uniformBeam(d,2e-3,0.2);
            rx = rd_receiver(c,[0 0 0],[0 0],5,zeroSamples(2),pointingFree(c,0.1));
            tc.verifyEqual(rd_capture(c,pk,rx),zeros(2,1));
            rx = rd_receiver(c,[0 0 0],[0 0],5,zeroSamples(2),pointingFree(c,0.25));
            tc.verifyGreaterThan(min(rd_capture(c,pk,rx)),0);
        end

        function jitterMovesTheDisc(tc)
            c = tc.c;
            a = c.rx.apertureRadius;
            [pk,~] = uniformBeam([0 0 1],1e-3,0.12);
            keep = abs(pk.xy(:,1))<=2*a;
            pk = struct('xy',pk.xy(keep,:),'dir',pk.dir(keep,:),'power',pk.power(keep), ...
                'ballistic',pk.ballistic(keep));
            s = zeroSamples(2);
            s.positionNormal = [0 0; 1 0];
            o = pointingFree(c,0.1);
            o.positionSigmaM = 3.5*a;
            rx = rd_receiver(c,[0 0 0],[0 0],5,s,o);
            gain = rd_capture(c,pk,rx);
            tc.verifyGreaterThan(gain(1),0);
            tc.verifyEqual(gain(2),0);
        end

        function flatSurfaceSnellFresnel(tc)
            c = clearWater(tc.c);
            g = sourceGeometry(40);
            air = rd_direct_mc(c,g,flatSurface(),7);
            q = c.optics.nWater*sind(40);
            tc.verifyEqual(vecnorm(air.dir(:,1:2),2,2),repmat(q/c.optics.nAir,numel(air.power),1), ...
                'AbsTol',1e-4);
            T = rp_fresnel(c.optics.nWater,c.optics.nAir,[q 0]);
            tc.verifyEqual(sum(air.power),T*c.source.power,'RelTol',1e-4);
            tc.verifyLessThan(abs(air.energyResidual),1e-12);
        end

        function flatSurfaceTotalInternalReflection(tc)
            c = clearWater(tc.c);
            g = sourceGeometry(55);
            air = rd_direct_mc(c,g,flatSurface(),7);
            tc.verifyEmpty(air.power);
            tc.verifyEqual(air.ballisticTirFraction,1,'AbsTol',1e-12);
            tc.verifyLessThan(abs(air.energyResidual),1e-12);
        end

        function roughSurfaceMatchesWaveField(tc)
            c = tc.c;
            m = toySea();
            sea = rd_surface(m,1.3,c.surface,[0 0]);
            xy = [0.4*randn(200,2);[3 -2.5;-4 1]];
            [eta,slope] = sea.evaluate(xy);
            [eta0,slope0] = RIS_wave_field(m,xy,1.3);
            tc.verifyEqual(eta,eta0,'AbsTol',1e-5);
            tc.verifyEqual(slope,slope0,'AbsTol',1e-3);
        end

        function roughSurfaceLedgerCloses(tc)
            c = tc.c;
            c.mc.photons = 2000; c.mc.chunkSize = 1000;
            g = sourceGeometry(40);
            sea = rd_surface(toySea(),0.7,c.surface,[0 0]);
            air = rd_direct_mc(c,g,sea,11);
            tc.verifyLessThan(abs(air.energyResidual),1e-9);
            tc.verifyLessThanOrEqual(sum(air.power),air.transmittedPowerW+1e-12);
        end

        function compressionConservesPowerAndCentroid(tc)
            n = 5000;
            d = [0.002*randn(n,2),ones(n,1)];
            pk = struct('xy',0.005*randn(n,2),'dir',d./vecnorm(d,2,2),'power',rand(n,1), ...
                'ballistic',rand(n,1)>0.3);
            out = rd_compress(pk,struct('positionM',5e-3,'directionCos',5e-3));
            tc.verifyLessThan(numel(out.power),n);
            tc.verifyEqual(sum(out.power),sum(pk.power),'RelTol',1e-12);
            tc.verifyEqual(out.power.'*out.xy,pk.power.'*pk.xy,'AbsTol',1e-12);
            tc.verifyEqual(vecnorm(out.dir,2,2),ones(numel(out.power),1),'AbsTol',1e-12);
        end

        function exactFovTailInMetrics(tc)
            c = tc.c;
            G = 0.01*rand(64,1);
            psi = [zeros(60,1);ones(4,1)];
            P = [1e-3 1e-1 10];
            m = rd_link_metrics(c,G,psi,P,'weak','weak');
            cc = c; cc.study.turbulence = 'weak'; cc.study.atmosphere = 'weak';
            r = rp_link_metrics(cc,struct('gain',G(1:60),'fovOutageExact',0,'fovOutageSample',0), ...
                P,c.metrics.order);
            pF = m.fovOutageExact;
            tc.verifyGreaterThan(pF,0);
            tc.verifyEqual(m.aber,(1-pF)*r.aber+pF/2,'AbsTol',1e-15);
            tc.verifyEqual(m.op,(1-pF)*r.op+pF,'AbsTol',1e-15);
        end

        function neighbourCoherenceMatchesRisPhase(tc)
            rng(3);
            pixels = 40; K = 9;
            fields = complex(randn(pixels,K),randn(pixels,K));
            sx = 400*randn(pixels,K); sy = 400*randn(pixels,K);
            [i,j] = ndgrid(1:3,1:3);
            support = repmat({(1:pixels).'},1,K);
            values = num2cell(fields,1); slopeX = num2cell(sx,1); slopeY = num2cell(sy,1);
            I = rd_pixel_intensity(support,values,slopeX,slopeY,pixels,[0.01 0.01],[i(:),j(:)],2);
            I0 = rp_pixel_intensity(fields,sx,sy,[0.01 0.01],0);
            tc.verifyEqual(I,I0,'RelTol',1e-10,'AbsTol',1e-12);
        end

        function directSelectionMapsPreParameterTrajectory(tc)
            family = ["steering","flat_top","flat_top","robust","robust"];
            widths = [0, 0.04, 0.22, 0.04, 0.21];
            traj = struct('flatABER',[0.05 0.20],'flatOP',[0.06 0.23], ...
                'robustABER',[0.04 0.19],'robustOP',[0.05 0.22],'focusWidthM',0.04);
            ch = rd_select(family,widths,true(1,5),'per_power',1,traj);
            tc.verifyEqual(squeeze(ch(2,:,1)),[1 1]);
            tc.verifyEqual(squeeze(ch(3,:,1)),[2 3]);
            tc.verifyEqual(squeeze(ch(4,:,1)),[4 5]);
            tc.verifyEqual(squeeze(ch(5,:,1)),[2 2]);
            frozen = rd_select(family,widths,true(1,5),'design_power',2,traj);
            tc.verifyEqual(squeeze(frozen(4,:,2)),[5 5]);
        end

        function requiredPowerRanking(tc)
            c = tc.c;
            P = 0:1:40;
            base = @(shift) min(0.5,10.^(-(P-shift)/5));
            curves.aber = [0.5*ones(1,numel(P));base(20);base(12);base(5);base(10)];
            curves.op = curves.aber;
            r = rd_rank(curves,P,c);
            tc.verifyEqual(r.aber.winners,4);
            tc.verifyTrue(r.aber.clear);
            tc.verifyEqual(r.aber.requiredDBm(1),Inf);
            tc.verifyEqual(r.aber.gainOverSteeringDB,15,'AbsTol',1e-9);
        end

        function activeTiles999PrunesBoardAndPreservesCone(tc)
            c = tc.c;
            g = calmRefBoard(c,30);
            base999 = rd_active_tiles(c,g);
            tc.verifyGreaterThanOrEqual(base999.coverageFraction,0.999);
            tc.verifyLessThan(base999.tileCount,400);
            tc.verifyGreaterThan(base999.tileCount,100);
            incRef = rp_incident_field(c,g,base999.referenceXY);
            tc.verifyEqual(base999.incidentPhaseRad,incRef.phaseRad,'AbsTol',1e-11);
            [q0,cone] = rd_rx_direction(c,base999);
            tc.verifyTrue(all(cone.lo<cone.hi));
            tc.verifyLessThan(norm(q0),c.optics.nAir);
        end

        function directOptimalSynthesisBeatsGridCapAndQuantizes(tc)
            c = tc.c;
            c.rx.coneAnchor = 'center';
            g = calmRefBoard(c,30);
            base = rd_active_tiles(c,g);
            q0 = rd_rx_direction(c,base);
            [target,ok] = rp_carrier_landing(c,g,[0 0],q0);
            tc.verifyTrue(ok);
            [pLow,infoLow] = rd_design_direct(c,g,base,target,[],'flat_top','op',10^(25/10)/1000);
            [pMid,infoMid] = rd_design_direct(c,g,base,target,[],'flat_top','op',10^(48/10)/1000);
            [~,infoRob] = rd_design_direct(c,g,base,target,[],'robust','op',10^(48/10)/1000);
            [~,infoWide] = rd_design_direct(c,g,base,target,[],'flat_top','op',10^(55/10)/1000, ...
                struct('jitterCov',(0.12^2)*eye(2)));
            tc.verifyGreaterThan(infoMid.requestedWidthM,infoLow.requestedWidthM);
            tc.verifyGreaterThan(infoRob.requestedWidthM,0.16);
            tc.verifyLessThan(infoRob.requestedWidthM,0.28);
            tc.verifyGreaterThan(infoWide.requestedWidthM,0.30);
            step = c.device.angleStepDeg;
            tc.verifyLessThan(max(abs(pMid.commandDeg/step-round(pMid.commandDeg/step)),[],'all'),1e-9);
            tc.verifyEqual(numel(pLow.unitIds),base.tileCount);
        end

        function latencyAndPosePredictorsViaRisDelayBeatHold(tc)
            c = tc.c;
            c.delay.sensorPosStdM = 0;
            c.delay.sensorAngleStdDeg = 0;
            Lmin = rd_delay('latency',c,'min');
            Lnom = rd_delay('latency',c,'nominal');
            Lmax = rd_delay('latency',c,'max');
            tc.verifyEqual(Lmin.horizonMs,15.1546,'AbsTol',0.1);
            tc.verifyEqual(Lnom.horizonMs,42.0412,'AbsTol',0.1);
            tc.verifyEqual(Lmax.horizonMs,68.9279,'AbsTol',0.1);

            m = syntheticMotionRecord();
            [predHold,stHold] = rd_delay('predict',c,m,15.0,'nominal','hold');
            [predAuto,stAuto] = rd_delay('predict',c,m,15.0,'nominal','auto');
            tc.verifyGreaterThanOrEqual(stAuto.covSamples,50);
            tc.verifyGreaterThanOrEqual(stAuto.selectionSamples,12);
            tc.verifyLessThan(norm(predAuto.R.'*predAuto.R-eye(3),'fro'),1e-12);
            tc.verifyLessThan(stAuto.rmsAngleDeg,0.5*stHold.rmsAngleDeg);
            tc.verifyLessThan(predAuto.angleErrorDeg,predHold.angleErrorDeg);
        end

        function causalPredictionIgnoresFutureData(tc)
            % Corrupting every sample strictly after t_meas = t_eval - h must not
            % alter the predicted pose, selected method, or covariance by a single bit.
            c = tc.c;
            m1 = syntheticMotionRecord();
            tEval = 15.0;
            Lnom = rd_delay('latency',c,'nominal');
            tMeas = tEval-Lnom.horizonS;
            m2 = m1;
            future = m2.t>tMeas+1e-12;
            tc.verifyGreaterThan(nnz(future),5);
            m2.bottomCenter(:,future) = 999;
            for k = find(future)
                m2.rotationMatrix(:,:,k) = RIS_rotation([1.2;-0.9;0.7]);
            end
            for method = {'hold','cv','ca','ar','vff_ar','harmonic','auto'}
                [p1,s1] = rd_delay('predict',c,m1,tEval,'nominal',method{1});
                [p2,s2] = rd_delay('predict',c,m2,tEval,'nominal',method{1});
                tc.verifyEqual(p2.p,p1.p,'AbsTol',0);
                tc.verifyEqual(p2.R,p1.R,'AbsTol',0);
                tc.verifyEqual(p2.selectedMethod,p1.selectedMethod);
                tc.verifyEqual(s2.poseCov,s1.poseCov,'AbsTol',0);
                tc.verifyEqual(s2.rateCov,s1.rateCov,'AbsTol',0);
                tc.verifyEqual(s2.recentInnovCov,s1.recentInnovCov,'AbsTol',0);
            end
        end

        function poseTransferShiftsReferencePhaseInvariantly(tc)
            % When referenceXY shifts from pDesign to aTrue.referenceXY, the
            % physical affine phase phi_0 + k0*b.(xi - ref) at every board point xi
            % must remain identical mod 2*pi.
            c = tc.c;
            k0 = 2*pi/c.source.wavelength;
            gTrue = calmRefBoard(c,10);
            baseTrue = rd_active_tiles(c,gTrue);
            q0 = rd_rx_direction(c,baseTrue);
            [target,~] = rp_carrier_landing(c,gTrue,[0 0],q0);

            lat = rd_delay('latency',c,'nominal');
            poseCov = diag([1e-4 1e-4 1e-4 deg2rad(0.2)^2 deg2rad(0.2)^2 deg2rad(0.1)^2]);
            jit = rd_delay('jitter',c,gTrue,baseTrue,target,10,lat,poseCov,zeros(6,6));
            tc.verifyGreaterThan(jit.sigmaIsoM,c.study.positionSigmaM);

            gDesign = gTrue;
            ang = deg2rad(0.4);
            gDesign.RRis = [cos(ang) 0 sin(ang);0 1 0;-sin(ang) 0 cos(ang)];
            gDesign.sourceLocal = gDesign.RRis.'*(gDesign.pTx-gDesign.pRis);
            gDesign.directionLocal = gDesign.RRis.'*gDesign.dTx;
            baseD = rd_active_tiles(c,gDesign);
            pDesign = rd_phase(c,gDesign,baseD,'robust',0.18,target);

            shiftedRef = baseTrue.allCenters+0.003;   % 3 mm centroid shift -> thousands of rad if uncompensated
            aDummy = struct('referenceXY',shiftedRef,'unitCenters',baseTrue.allCenters, ...
                'unitDirectPowerW',ones(1600,1)*1e-4,'lcXY',[0 0],'qIn',[0.3 -0.4], ...
                'powerW',1e-3,'unitId',baseD.unitIds(1));
            [pEval,rWave] = rd_apply_program(c,gTrue,aDummy,[],pDesign,baseTrue);
            tc.verifyEqual(pEval.commandDeg,pDesign.commandDeg);
            tc.verifyTrue(rWave.valid(1));

            xi = baseD.unitCenters+0.004*[-1 0.5];
            phiBefore = pDesign.phaseAtReferenceRad+k0*sum(pDesign.gradientOverK0.*(xi-pDesign.referenceXY),2);
            phiAfter  = pEval.phaseAtReferenceRad+k0*sum(pEval.gradientOverK0.*(xi-pEval.referenceXY),2);
            diffWrap = angle(exp(1i*(phiAfter-phiBefore)));
            tc.verifyLessThan(max(abs(diffWrap)),1e-11);
        end

        function fadingLookupClampingMatchesRisPhase(tc)
            c = tc.c;
            g = calmRefBoard(c,30);
            base = rd_active_tiles(c,g);
            q0 = rd_rx_direction(c,base);
            [target,~] = rp_carrier_landing(c,g,[0 0],q0);
            b = rd_link_budget(c,g,base,target,[],[],'weak','weak');
            % Evaluate at extreme low (1e-18 W) and extreme high (1e6 W) powers
            sol = rd_optimal_width(c,b,'robust','op',[1e-18;1e6]);
            tc.verifyTrue(all(sol.predictedOP>=0 & sol.predictedOP<=1));
            tc.verifyTrue(all(sol.predictedABER>=0 & sol.predictedABER<=0.5));
            % Compare constant-gain inner fading expectation directly with rp_link_metrics
            cc = c; cc.study.turbulence = 'weak'; cc.study.atmosphere = 'weak';
            Gconst = 0.005;
            b.dWeights = 1; b.dTailMass = 0; b.dNodes = 0; b.pF = 0;
            fading = b.fading;
            for Pt = [1e-16, 1e6]
                rRef = rp_link_metrics(cc,struct('gain',Gconst,'fovOutageExact',0,'fovOutageSample',0), ...
                    Pt,c.metrics.order);
                logClamped = max(fading.logPower(1),min(fading.logPower(end),log10(max(Pt*Gconst,realmin))));
                tc.verifyEqual(ppval(fading.berPP,logClamped),rRef.aber,'AbsTol',1e-12);
                tc.verifyEqual(ppval(fading.cdfPP,logClamped),rRef.op,'AbsTol',1e-12);
            end
        end

        function effectiveJitterUsesFixedWorldRxPlaneUnderHeave(tc)
            % Under +-1.5 m board heave at z = 10 m, the RX plane remains fixed at
            % world height Z = Zc + z (not moving with pRis(3)), so at fixed
            % underwater incidence and exit direction the attitude sensitivity
            % scales linearly with z_eff = (Zc + z) - pRis(3) - thickness.
            c = tc.c;
            c.rx.coneAnchor = 'center';
            z = 10;
            g0 = calmRefBoard(c,z);
            Z = g0.rxPlaneZ;
            base0 = rd_active_tiles(c,g0);
            q0 = rd_rx_direction(c,base0);
            [target0,~] = rp_carrier_landing(c,g0,[0 0],q0);

            % Keep underwater TX-to-board relative vector fixed (isolating RIS-to-RX lever)
            gCrest = g0;
            gCrest.pRis(3) = g0.pRis(3)+1.5;
            gCrest.pTx(3) = g0.pTx(3)+1.5;
            gCrest.rxPlaneZ = Z;
            baseCrest = rd_active_tiles(c,gCrest);
            [targetCrest,~] = rp_carrier_landing(c,gCrest,[0 0],q0);

            gTrough = g0;
            gTrough.pRis(3) = g0.pRis(3)-1.5;
            gTrough.pTx(3) = g0.pTx(3)-1.5;
            gTrough.rxPlaneZ = Z;
            baseTrough = rd_active_tiles(c,gTrough);
            [targetTrough,~] = rp_carrier_landing(c,gTrough,[0 0],q0);

            lat = rd_delay('latency',c,'nominal');
            cZeroBase = c;
            cZeroBase.study.positionSigmaM = 0;
            poseCov = diag([0 0 0 deg2rad(0.25)^2 deg2rad(0.25)^2 0]);

            % 1) Identical incidence & exit direction q0: attitude lever scales linearly with z_eff
            jit0 = rd_delay('jitter',cZeroBase,g0,base0,target0,z,lat,poseCov,zeros(6,6));
            jitCrest = rd_delay('jitter',cZeroBase,gCrest,baseCrest,targetCrest,z,lat,poseCov,zeros(6,6));
            jitTrough = rd_delay('jitter',cZeroBase,gTrough,baseTrough,targetTrough,z,lat,poseCov,zeros(6,6));

            tc.verifyEqual(jit0.planeZ,Z,'AbsTol',1e-12);
            tc.verifyEqual(jitCrest.planeZ,Z,'AbsTol',1e-12);
            tc.verifyEqual(jitTrough.planeZ,Z,'AbsTol',1e-12);
            tc.verifyEqual(jitTrough.zEffectiveM-jitCrest.zEffectiveM,3.0,'AbsTol',1e-12);
            tc.verifyEqual(jitCrest.sigmaPredM/jit0.sigmaPredM, ...
                jitCrest.zEffectiveM/jit0.zEffectiveM,'RelTol',2e-3);
            tc.verifyEqual(jitTrough.sigmaPredM/jit0.sigmaPredM, ...
                jitTrough.zEffectiveM/jit0.zEffectiveM,'RelTol',2e-3);

            % 2) Realistic tracked seafloor TX + fixed world RX target0 on Z = Zc + 10:
            %    verify J matches direct perturbation of RIS_dynamic's fixed-plane carrier landing
            gTrack = g0;
            gTrack.pRis(3) = g0.pRis(3)+1.2;
            dTrack = (gTrack.pRis-g0.pTx)/norm(gTrack.pRis-g0.pTx);
            v = cross(g0.dTx,dTrack); sv = norm(v);
            K = [0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0]/max(sv,1e-12);
            gTrack.dTx = dTrack;
            gTrack.RTx = (eye(3)+sin(atan2(sv,dot(g0.dTx,dTrack)))*K+(1-dot(g0.dTx,dTrack))*(K*K))*g0.RTx;
            gTrack.sourceLocal = gTrack.RRis.'*(g0.pTx-gTrack.pRis);
            gTrack.directionLocal = gTrack.RRis.'*dTrack;
            gTrack.rxPlaneZ = Z;
            baseTrack = rd_active_tiles(c,gTrack);
            jitTrack = rd_delay('jitter',cZeroBase,gTrack,baseTrack,target0,z,lat,poseCov,zeros(6,6));
            pSteer = rd_phase(c,gTrack,baseTrack,'steering',0,target0);
            bFixed = pSteer.gradientOverK0(1,:);
            epsRad = 1e-5;
            Jslab = zeros(2,2);
            for ax = 1:2
                da = zeros(3,1); da(ax) = epsRad;
                Rp = gTrack.RRis*RIS_rotation(da);
                Rm = gTrack.RRis*RIS_rotation(-da);
                gp = gTrack; gp.RRis = Rp; gp.directionLocal = Rp.'*dTrack;
                gm = gTrack; gm.RRis = Rm; gm.directionLocal = Rm.'*dTrack;
                qp = c.optics.nWater*gp.directionLocal(1:2).'+bFixed;
                qm = c.optics.nWater*gm.directionLocal(1:2).'+bFixed;
                xp = rp_carrier_landing(c,gp,[0 0],qp);
                xm = rp_carrier_landing(c,gm,[0 0],qm);
                Jslab(:,ax) = (xp(:)-xm(:))/(2*epsRad);
            end
            tc.verifyEqual(jitTrack.jacobian(:,4:5),Jslab,'RelTol',0.01);
        end

        function innovationSafetyValveBroadensSpotOnTransient(tc)
            c = tc.c;
            c.rx.coneAnchor = 'center';
            g = calmRefBoard(c,30);
            base = rd_active_tiles(c,g);
            q0 = rd_rx_direction(c,base);
            [target,~] = rp_carrier_landing(c,g,[0 0],q0);
            lat = rd_delay('latency',c,'nominal');
            poseCov = diag([1e-4 1e-4 1e-4 deg2rad(0.12)^2 deg2rad(0.12)^2 deg2rad(0.05)^2]);

            jitQuiet = rd_delay('jitter',c,g,base,target,30,lat,poseCov,zeros(6),poseCov);
            jitBurst = rd_delay('jitter',c,g,base,target,30,lat,poseCov,zeros(6),12*poseCov);
            tc.verifyFalse(jitQuiet.valve.active);
            tc.verifyTrue(jitBurst.valve.active);
            tc.verifyGreaterThan(jitBurst.sigmaIsoM,jitQuiet.sigmaIsoM);

            bQuiet = rd_link_budget(c,g,base,target,[],jitQuiet.covEff,'weak','weak');
            bBurst = rd_link_budget(c,g,base,target,[],jitBurst.covEff,'weak','weak');
            Pt = 10^(48/10)/1000;
            wQuiet = rd_optimal_width(c,bQuiet,'robust','op',Pt);
            wBurst = rd_optimal_width(c,bBurst,'robust','op',Pt);
            tc.verifyGreaterThan(wBurst.widthM,wQuiet.widthM);
        end

        function onedriveMotionAdapterLoadsCleanlyAndPredicts(tc)
            c = tc.c;
            odCsv = fullfile(c.paths.root,'date_set','OneDrive','LCS_DesignPretension', ...
                'IrregularWaves','Operative','Data','095_IW_OP_01.csv');
            tc.assumeTrue(isfile(odCsv),'OneDrive CSV not present on this machine.');

            % 1) Default prototype mode: Froude 1:96 (L*96, t*sqrt(96), 100 Hz PCHIP)
            mProto = rd_motion_onedrive(odCsv);
            tc.verifyEqual(mProto.source,'onedrive');
            tc.verifyEqual(mProto.meta.scaleMode,"prototype");
            tc.verifyTrue(mProto.meta.froudeConsistent);
            tc.verifyEqual(mProto.meta.timeScale,sqrt(96),'RelTol',1e-12);
            tc.verifyEqual(mProto.meta.positionScaleM,96e-3,'RelTol',1e-12);
            tc.verifyEqual(median(diff(mProto.t)),0.01,'AbsTol',1e-12);
            tc.verifyTrue(all(isfinite(mProto.bottomCenter),'all'));
            tc.verifyTrue(all(isfinite(mProto.rotationMatrix),'all'));
            tc.verifyLessThan(norm(mProto.rotationMatrix(:,:,100).'*mProto.rotationMatrix(:,:,100)-eye(3),'fro'),1e-12);
            tc.verifyTrue(mProto.meta.waveProbesIgnored);

            % 2) Explicit model-scale stress mode: timeScale = 1, L_model in m, Froude ratio verified
            mModel = rd_motion_onedrive(odCsv,struct('scaleMode','model_stress','timeRangeS',[20 27.5]));
            tc.verifyEqual(mModel.meta.scaleMode,"model_stress");
            tc.verifyFalse(mModel.meta.froudeConsistent);
            tc.verifyEqual(mProto.meta.durationS/mModel.meta.durationS,sqrt(96),'RelTol',1e-2);
            tc.verifyEqual(mProto.meta.surgeStdM/mModel.meta.surgeStdM,96,'RelTol',2e-2);
            tc.verifyEqual(mProto.meta.rmsTiltDeg,mModel.meta.rmsTiltDeg,'RelTol',2e-2);

            % 3) Strictly causal prediction on Froude-prototype real tank motion beats hold
            tEval = mProto.t(end)-0.2;
            [~,stHold] = rd_delay('predict',c,mProto,tEval,'nominal','hold');
            [~,stVff]  = rd_delay('predict',c,mProto,tEval,'nominal','vff_ar');
            tc.verifyLessThan(stVff.rmsAngleDeg,0.6*stHold.rmsAngleDeg);
        end

        function causalPredictionIgnoresFutureNativeSamples(tc)
            % Corrupting raw m.native samples strictly after t_meas AND rebuilding
            % full-record PCHIP (which alters m.bottomCenter/R in [t_meas-0.2s, t_meas])
            % must not change predicted pose, selected method, or covariances by a single bit.
            c = tc.c;
            odCsv = fullfile(c.paths.root,'date_set','OneDrive','LCS_DesignPretension', ...
                'IrregularWaves','Operative','Data','095_IW_OP_01.csv');
            tc.assumeTrue(isfile(odCsv),'OneDrive CSV not present on this machine.');
            m1 = rd_motion_onedrive(odCsv);
            tEval = m1.t(end)-1.0;
            Lnom = rd_delay('latency',c,'nominal');
            tMeas = tEval-Lnom.horizonS;

            m2 = m1;
            futNat = m2.native.t>tMeas+1e-12;
            tc.verifyGreaterThan(nnz(futNat),5);
            m2.native.p(:,futNat) = 999;
            m2.native.ang(:,futNat) = 1.2;
            for k = find(futNat)
                m2.native.R(:,:,k) = RIS_rotation([1.2;1.2;1.2]);
            end
            % Rebuild full-record PCHIP from corrupted native knots so pre-tMeas dense samples DO change
            m2.bottomCenter = interp1(m2.native.t.',m2.native.p.',m2.t.','pchip').';
            m2.p = m2.bottomCenter;
            angCorrupt = interp1(m2.native.t.',m2.native.ang.',m2.t.','pchip').';
            for k = 1:numel(m2.t)
                m2.rotationMatrix(:,:,k) = RIS_rotation(angCorrupt(:,k));
            end
            m2.R = m2.rotationMatrix;
            % Confirm global PCHIP really did leak into t <= tMeas on the dense array
            preIdx = m1.t<=tMeas & m1.t>=tMeas-0.15;
            tc.verifyGreaterThan(max(abs(m2.bottomCenter(:,preIdx)-m1.bottomCenter(:,preIdx)),[],'all'),1.0);

            for method = {'hold','cv','ca','ar','vff_ar','harmonic','auto'}
                [p1,s1] = rd_delay('predict',c,m1,tEval,'nominal',method{1});
                [p2,s2] = rd_delay('predict',c,m2,tEval,'nominal',method{1});
                tc.verifyEqual(p2.p,p1.p,'AbsTol',0);
                tc.verifyEqual(p2.R,p1.R,'AbsTol',0);
                tc.verifyEqual(p2.selectedMethod,p1.selectedMethod);
                tc.verifyEqual(s2.poseCov,s1.poseCov,'AbsTol',0);
                tc.verifyEqual(s2.rateCov,s1.rateCov,'AbsTol',0);
                tc.verifyEqual(s2.recentInnovCov,s1.recentInnovCov,'AbsTol',0);
            end
        end
    end
end

function [pk,Ih] = uniformBeam(d,h,half)
[x,y] = meshgrid(-half:h:half);
n = numel(x);
Ih = 1;
pk = struct('xy',[x(:),y(:)],'dir',repmat(d/norm(d),n,1),'power',repmat(Ih*h^2,n,1), ...
    'ballistic',true(n,1));
end

function s = zeroSamples(n)
s = struct('positionNormal',zeros(n,2),'angleNormal',zeros(n,2),'n',n,'seed',0);
end

function o = pointingFree(c,fov)
o = c.study;
o.positionSigmaM = 0;
o.angleSigmaRad = 0;
o.angleBiasRad = [0 0];
o.fovHalfAngleRad = fov;
end

function c = clearWater(c)
c.water.absorption = 0;
c.water.scattering = 0;
c.mc.photons = 200;
c.mc.chunkSize = 200;
c.source.divergence = 1e-7;
c.source.waist = 1e-4;
end

function g = sourceGeometry(incidenceDeg)
R = [cosd(incidenceDeg) 0 sind(incidenceDeg); 0 1 0; -sind(incidenceDeg) 0 cosd(incidenceDeg)];
g = struct('RTx',R,'dTx',R(:,3),'pTx',[0;0;-5]);
end

function sea = flatSurface()
motion.parameters.startTime = 0;
motion.wave = struct('omega',0,'coefficient',0,'kx',0,'ky',0);
settings = struct('gridStep',1,'gridHalfWidth',0,'marchStep',1,'rootTolerance',1e-9);
sea = rd_surface(motion,0,settings,[0;0]);
end

function m = toySea()
m.parameters.startTime = 0;
m.wave = struct('omega',[1.1;2.0;3.1],'kx',[0.6;1.5;-2.4],'ky',[0.2;-0.9;1.7], ...
    'coefficient',[0.05;0.02i;0.01-0.005i]);
end

function g = calmRefBoard(c,z)
g = wris_reference(c);
g.sourceLocal = g.RRis.'*(g.pTx-g.pRis);
g.directionLocal = g.RRis.'*g.dTx;
g.hIn = c.ris.thickness*c.optics.screenFraction;
g.hOut = c.ris.thickness-g.hIn;
g.zTop = c.ris.thickness;
g.rxPlaneZ = g.pRis(3)+g.hIn+z;
g.rxDesired = [g.pRis(1:2);g.rxPlaneZ];
g.time = 0;
g.incidenceDeg = acosd(g.directionLocal(3));
end

function m = syntheticMotionRecord()
t = 0:0.01:18;
nt = numel(t);
p = [0.08*sin(2*pi*0.25*t); 0.05*cos(2*pi*0.31*t); 0.15*sin(2*pi*0.38*t+0.3)];
R = zeros(3,3,nt);
for k = 1:nt
    roll = deg2rad(4.0*sin(2*pi*0.35*t(k))+1.2*cos(2*pi*0.52*t(k)));
    pitch = deg2rad(3.2*cos(2*pi*0.29*t(k)+0.4));
    R(:,:,k) = RIS_rotation([roll;pitch;0]);
end
m = struct('t',t,'bottomCenter',p,'rotationMatrix',R);
end
