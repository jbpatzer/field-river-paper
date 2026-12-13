function c = findlinearwavespeeds(sigma,c,alpha,kappa,exactflag)
dzc = 1e-3;
zc1 = 0; Hc1 = H(zc1,0,sigma,c,alpha,kappa);
zc2 = dzc; Hc2 = H(zc2,0,sigma,c,alpha,kappa);
while Hc1*Hc2>0
    zc1 = zc2; Hc1 = Hc2;
    zc2 = zc1+dzc; Hc2 = H(zc2,0,sigma,c,alpha,kappa);
end

z0 = fzero(@(z0) H(z0,0,sigma,c,alpha,kappa),[zc1 zc2]);

if exactflag
    sin_az0 = sin(alpha * z0); cos_az0 = cos(alpha * z0);

    G_z0  = z0 * sin_az0 - kappa * cos_az0;
    Gp_z0 = (1 + alpha * kappa) * sin_az0 + alpha * z0 * cos_az0;

    H0p_z0  = (sigma + 1 - 3*z0^2 + alpha*kappa*(z0^2 - 1)) * sin_az0 ...
        + z0 * (2*kappa + alpha*(sigma + 1 - z0^2)) * cos_az0;

    H0pp_z0 = (4*alpha*kappa*z0 - 6*z0 - alpha^2*z0*(sigma + 1 - z0^2)) * sin_az0 ...
        + (2*kappa + 2*alpha*(sigma + 1 - 3*z0^2) - alpha^2*kappa*(z0^2 - 1)) * cos_az0;

    c0 = - (c * G_z0) / H0p_z0;
    D0 = (G_z0 + c * c0 * Gp_z0 + 0.5 * (c0^2) * H0pp_z0) / H0p_z0;

else
    k = (0:3)*1e-2;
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

c = 2*z0*c0+2*sqrt(Dbar*(1-z0^2))*[1 -1];

%%
function f = H(z,k,sigma,c,alpha,kappa)
f = (sigma+c*1i*k-k^2+1-z.^2).*z.*sin(alpha*z)-kappa*(c*1i*k-k^2+1-z.^2).*cos(alpha*z);

%%
function f = H2(z,k,sigma,c,alpha,kappa)
g = H(z(1)+1i*z(2),k,sigma,c,alpha,kappa);
f = [real(g) imag(g)];