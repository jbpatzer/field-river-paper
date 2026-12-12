format compact
c = 1; alpha = 0.1;
sigma = linspace(0,100,251); kappa = linspace(0,10,251);
sigma = sigma(2:end); kappa = kappa(2:end);
cp = zeros(length(sigma),length(kappa));
cm = zeros(length(sigma),length(kappa));
cpa = zeros(length(sigma),length(kappa));
cma = zeros(length(sigma),length(kappa));
for i = 1:length(sigma)
    disp(i)
    for j = 1:length(kappa)
        c0 = findlinearwavespeeds(sigma(i),c,alpha,kappa(j));
        cp(i,j) = c0(1); cm(i,j) = c0(2);
        rho = alpha*sigma(i)/kappa(j);
        cpa(i,j) = (c+2*rho)/(1+rho);
        cma(i,j) = (c-2*rho)/(1+rho);
    end
end

figure(1),clf
subplot(2,2,1)
surf(sigma,kappa,real(cp'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex'), title(sprintf('$c^+$, $c=1$, $\\alpha = $%g',alpha),'interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
zlim([1 2])
shading interp

subplot(2,2,2)
surf(sigma,kappa,real(cm'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex'), title(sprintf('$c^-$, $c=1$, $\\alpha = $%g',alpha),'interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
zlim([-2 1])
shading interp

subplot(2,2,3)
surf(sigma,kappa,real(cpa'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex'), title('$c^+$, asymptotic, $\alpha \ll 1$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
zlim([1 2])
shading interp

subplot(2,2,4)
surf(sigma,kappa,real(cma'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex'), title('$c^-$, asymptotic, $\alpha \ll 1$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
zlim([-2 1])
shading interp