function G = rd_spot_model(d,family,width,exponent,budget)
%RD_SPOT_MODEL Analytical aperture-integrated gain G(d; w, k) with beamlet convolution.
%   G = rd_spot_model(d,family,width,exponent,budget)
%   Evaluates the receiver aperture gain (received power / 1 W) at radial
%   offsets d (m) for a unit-power target spot ('flat_top' or 'robust')
%   convolved with the isotropic single-tile beamlet kernel (sigma_b) and
%   integrated over the circular receiver disc of radius a:
%     I_spot(rho) = (I_target * K_beamlet)(rho),
%     G(d)        = eta * kappa_cos * int_{|x - (d,0)| <= a} I_spot(|x|) d^2x.
d = d(:);
a = budget.apertureRadiusM;
sb = max(budget.beamletSigmaM,2e-3);
w = max(width,1e-4);

% 1. Beamlet-convolved radial irradiance profile I_bal(rho) via scaled Bessel I_0
switch family
    case 'flat_top'
        [rSrc,wSrc] = glInterval(0,w,28);
        I0 = repmat(1/(pi*w^2),numel(rSrc),1);
        rMax = w+5*sb+a;
    case 'robust'
        k = exponent;
        s = w/sqrt(2*gamma(1+2/k));
        % Truncate Weibull integral at u = 1 - 1e-6
        rCut = s*(-log(1e-6))^(1/k);
        [rSrc,wSrc] = glInterval(0,rCut,36);
        rn = max(rSrc,1e-9)/s;
        I0 = (k/(2*pi*s^2))*(rn.^(k-2)).*exp(-(rn.^k));
        rMax = rCut+5*sb+a;
    otherwise
        error('rd:SpotModel','Unsupported spot family "%s".',family);
end

rhoGrid = linspace(0,max(rMax,max(d)+a+2*sb),64).';
diffMat = (rhoGrid-rSrc.').^2/(2*sb^2);
argMat = (rhoGrid*rSrc.')/(sb^2);
kernel = (1/sb^2)*exp(-diffMat).*besseli(0,argMat,1);
Ibal = kernel*(wSrc.*rSrc.*I0);

% Renormalize radial integral 2*pi * int rho I_bal(rho) d rho = 1
dr = rhoGrid(2)-rhoGrid(1);
trapW = ones(size(rhoGrid))*dr; trapW([1 end]) = 0.5*dr;
totalMass = 2*pi*sum(rhoGrid.*Ibal.*trapW);
if totalMass>0
    Ibal = Ibal/totalMass;
end

% 2. Exact disc-area quadrature (4 radial x 12 azimuth, symmetric in +/- sin phi)
[tNodes,tWeights] = rp_gauss_legendre(4);
radDisc = a*sqrt(0.5*(tNodes(:)+1));
wRad = 0.5*tWeights(:);
phi = pi*((1:8)-0.5)/8;   % half-circle suffices by radial symmetry!
[RR,PP] = ndgrid(radDisc,phi);
xLocal = RR(:).*cos(PP(:));
yLocal = RR(:).*sin(PP(:));
wNode = repmat(wRad,numel(phi),1)/numel(phi);

dx = d+xLocal.';                              % numel(d) x 32
dy2 = (yLocal.').^2;                          % 1 x 32
rhoSample = sqrt(dx.^2+dy2);
Isample = interp1(rhoGrid,Ibal,rhoSample,'linear',0);
meanIrradiance = Isample*wNode;
G = budget.eta*budget.kappaCos*(pi*a^2)*max(0,meanIrradiance);
end

function [x,w] = glInterval(a,b,n)
[nodes,weights] = rp_gauss_legendre(n);
x = 0.5*(b-a)*nodes(:)+0.5*(a+b);
w = 0.5*(b-a)*weights(:);
end
