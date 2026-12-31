l0 = linspace(0,5,10000);
c0 = linspace(0,5,2000);
[cTW,l] = meshgrid(c0,l0);
alpha = 4; c = 4; kappa = 1; sigma = 1;
[cp, cpTW] = findwavespeeds(sigma,c,alpha,kappa,[]);
g = sqrt(l.^2-cTW.*l+1);
f = g.*tan(alpha*g)-kappa*(c-cTW).*l./((c-cTW).*l-sigma);
% f(abs(imag(f))>1e-6) = 1e6;
clf
hold on
contour(cTW,l,f,[0 0],'k','linewidth',1.6)
plot(cp*[1 1],[l0(1) l0(end)],'k--','linewidth',1.6)
plot(cpTW*[1 1],[l0(1) l0(end)],'k:','linewidth',1.6)
grid on
xlabel('$c_p$','interpreter','latex')
ylabel('$\lambda$','interpreter','latex')
legend('$f(c_p,\lambda)=0$','$c_+$, exact','$c_p$','interpreter','latex')
title(sprintf('$\\sigma = $ %2.2f, $c = $ %3.2f, $\\alpha = $ %3.2f, $\\kappa$ = %2.2f',sigma,c,alpha,kappa),'interpreter','latex')
set(gca,'Fontsize',18)
hold off