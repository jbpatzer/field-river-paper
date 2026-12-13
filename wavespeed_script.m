format compact
exactflag = true;
c = 1; alpha = 0.01;
sigma = linspace(0,1/alpha,251); kappa = linspace(0,2,251);
sigma = sigma(2:end); kappa = kappa(2:end);
cp = zeros(length(sigma),length(kappa));
cm = zeros(length(sigma),length(kappa));
cpa = zeros(length(sigma),length(kappa));
cma = zeros(length(sigma),length(kappa));
for i = 1:length(sigma)
    if (mod(i,10)==0)&&(~exactflag), disp(i), end
    for j = 1:length(kappa)
        c0 = findlinearwavespeeds(sigma(i),c,alpha,kappa(j),exactflag);
        if abs(imag(c0(1)))>1e-8, c0(1) = 0; end
        if abs(imag(c0(2)))>1e-8, c0(2) = 0; end
        cp(i,j) = c0(1); cm(i,j) = c0(2);
        rho = alpha*sigma(i)/kappa(j);
        cpa(i,j) = (c+2*rho)/(1+rho);
        cma(i,j) = (c-2*rho)/(1+rho);
    end
end

figure(1),clf
subplot(2,2,1)
surf(sigma,kappa,real(cp'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
if ceil(log10(alpha))==log10(alpha)
    title(sprintf('$c^+$, $c=1$, $\\alpha = 10^{%i}$',log10(alpha)),'interpreter','latex')
else
    title(sprintf('$c^+$, $c=1$, $\\alpha = $%g',alpha),'interpreter','latex')
end
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
% zlim([1 2])
shading interp

subplot(2,2,2)
surf(sigma,kappa,real(cm'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
if ceil(log10(alpha))==log10(alpha)
    title(sprintf('$c^-$, $c=1$, $\\alpha = 10^{%i}$',log10(alpha)),'interpreter','latex')
else
    title(sprintf('$c^-$, $c=1$, $\\alpha = $%g',alpha),'interpreter','latex')
end
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
% zlim([-2 1])
shading interp

subplot(2,2,3)
surf(sigma,kappa,real(cpa'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex'), title('$c^+$, asymptotic, $\alpha \ll 1$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
% zlim([1 2])
shading interp

subplot(2,2,4)
surf(sigma,kappa,real(cma'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex'), title('$c^-$, asymptotic, $\alpha \ll 1$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
% zlim([-2 1])
shading interp