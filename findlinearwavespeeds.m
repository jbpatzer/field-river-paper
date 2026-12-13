function c = findlinearwavespeeds(sigma,c,alpha,kappa)
dzc = 1e-3;
zc1 = 0; Hc1 = H(zc1,0,sigma,c,alpha,kappa);
zc2 = dzc; Hc2 = H(zc2,0,sigma,c,alpha,kappa);
while Hc1*Hc2>0
    zc1 = zc2; Hc1 = Hc2;
    zc2 = zc1+dzc; Hc2 = H(zc2,0,sigma,c,alpha,kappa);
end

z0 = fzero(@(z0) H(z0,0,sigma,c,alpha,kappa),[zc1 zc2]);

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

Dbar = z0*D0+1-c0^2;

c = 2*z0*c0+2*sqrt(Dbar*(1-z0^2))*[1 -1];

%%
function f = H(z,k,sigma,c,alpha,kappa)
f = (sigma+c*1i*k-k^2+1-z.^2).*z.*sin(alpha*z)-kappa*(c*1i*k-k^2+1-z.^2).*cos(alpha*z);

%%
function f = H2(z,k,sigma,c,alpha,kappa)
g = H(z(1)+1i*z(2),k,sigma,c,alpha,kappa);
f = [real(g) imag(g)];