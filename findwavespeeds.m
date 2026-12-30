function [cp,cpTW,cm,cmTW,lamp,lamm,z0,c0,D0] = findwavespeeds(sigma,c,alpha,kappa,guess,varargin)

rng(1);

%Find linear wave speeds
dzc = 1e-3;
zc1 = 0; Hc1 = H(zc1,0,sigma,c,alpha,kappa);
zc2 = dzc; Hc2 = H(zc2,0,sigma,c,alpha,kappa);
while Hc1*Hc2>0
    zc1 = zc2; Hc1 = Hc2;
    zc2 = zc1+dzc; Hc2 = H(zc2,0,sigma,c,alpha,kappa);
end

z0 = fzero(@(z0) H(z0,0,sigma,c,alpha,kappa),[zc1 zc2],optimset('display','off'));
if ~isempty(varargin)
    exactflag = varargin{1};
else
    exactflag = true;
end
if exactflag

    % A = 1 - z0^2;
    % B = sigma + 1 - z0^2;
    % 
    % D = alpha * (z0^2 * B^2 - kappa^2 * A^2) + kappa * (A * B + 2 * sigma * z0^2);
    % 
    % c0 = (c * kappa * sigma * z0) / D;
    % D0 = (-kappa * sigma * z0 + c0 * ( ...
    %     c * (kappa * A + alpha * (kappa^2 * A + z0^2 * B)) + ...
    %     z0 * c0 * (kappa * (sigma - 2*A) + alpha * (2*kappa^2 * A + B^2 - 2*z0^2 * B)) ...
    %     )) / D;

    cs = cos(alpha*z0); sn = sin(alpha*z0);
    G = z0*sn-kappa*cs;
    H0p = (sigma+1-3*z0^2+alpha*kappa*(1-z0^2))*sn+(alpha*z0*(sigma+1-z0^2)+2*kappa*z0)*cs;

    c0 = -c*G/H0p;

    Gp = (1+alpha*kappa)*sn+alpha*z0*cs;
    H0pp = ((-6-4*alpha*kappa)*z0-alpha^2*z0*(sigma+1-z0^2))*sn + ...
        (2*alpha*(sigma+1-3*z0^2)+alpha^2*kappa*(1-z0^2)+2*kappa)*cs;

    D0 = (0.5*c0^2*H0pp+c*c0*Gp+G)/H0p;


else
    k2 = 2*1e-2; zreal = z0+10;
    while abs(zreal-z0)>1e-8
        k2 = k2/2;
        sol = fsolve(@(z) H2(z,k2,sigma,c,alpha,kappa),[z0,0],optimset('display','off'));
        zreal = sol(1);
    end

    k = linspace(0,k2,3);
    z = zeros(size(k));
    sol = fsolve(@(z) H2(z,k(1),sigma,c,alpha,kappa),[z0,0],optimset('display','off'));
    z(1) = sol(1)+1i*sol(2);
    for i = 2:length(k)
        sol = fsolve(@(z) H2(z,k(i),sigma,c,alpha,kappa),[real(z(i-1)) imag(z(i-1))],optimset('display','off'));
        z(i) = sol(1)+1i*sol(2);
    end

    coeffs = polyfit(k.^2,real(z),1);
    D0 = coeffs(1);

    coeffs = polyfit(k,imag(z),1);
    c0 = coeffs(1);
end

Dbar = 2*z0*D0+1-c0^2;
cad = 2*z0*c0; cD = 2*sqrt(Dbar*(1-z0^2));
cp = cad+cD; cm = cad-cD;
options = optimoptions('fsolve','display','off','FunctionTolerance',1e-16);
l = 0.02; dl = 1e-2;
F0 = F(cp,l,sigma,c,alpha,kappa); F1 = F0; 
while F1*F0>0
    F1 = F0;
    l = l+dl;
    F0 = F(cp,l,sigma,c,alpha,kappa);
end

l = fzero(@(l) F(cp,l,sigma,c,alpha,kappa),1);
guess(1) = cp; guess(2) = l;
x = fsolve(@(x) fn(x,sigma,c,alpha,kappa),guess(1:2),options);
cpTW = x(1); lamp = x(2);

F0 = F(-cm,0,sigma,-c,alpha,kappa); F1 = F0; l = 0;
while F1*F0>0
    F1 = F0;
    l = l+dl;
    F0 = F(-cm,l,sigma,-c,alpha,kappa);
end
l = fzero(@(l) F(-cm,l,sigma,-c,alpha,kappa),1);
guess(3) = -cm; guess(4) = l;
x = fsolve(@(x) fn(x,sigma,-c,alpha,kappa),guess(3:4),options);
cmTW = -x(1); lamm = x(2);

%%
function f = H(z,k,sigma,c,alpha,kappa)
f = (sigma+c*1i*k-k^2+1-z.^2).*z.*sin(alpha*z)-kappa*(c*1i*k-k^2+1-z.^2).*cos(alpha*z);

%%
function f = H2(z,k,sigma,c,alpha,kappa)
g = H(z(1)+1i*z(2),k,sigma,c,alpha,kappa);
f = [real(g) imag(g)];


%%
function f = fn(x,sigma,c,alpha,kappa)
cp = x(1); lam = x(2);
f = [abs(F(cp,lam,sigma,c,alpha,kappa)); abs(dF(cp,lam,sigma,c,alpha,kappa))]/min(alpha,1)/min(sigma,1);

%%
function f = gam(cp,lam)
f = sqrt(lam.^2-cp.*lam+1);

%%
function f = F(cp,lam,sigma,c,alpha,kappa)
g = gam(cp,lam);
f = g.*tan(alpha*g)-kappa*(1+sigma./((c-cp).*lam-sigma));

%%
function f = dF(cp,lam,sigma,c,alpha,kappa)
g = gam(cp,lam);
f = (lam-0.5*cp)*(tan(alpha*g)./g+alpha./cos(alpha*g).^2)+sigma*kappa*(c-cp)./((c-cp)*lam-sigma).^2;