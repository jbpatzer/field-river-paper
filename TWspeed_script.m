format compact
exactflag = true;
c = 1; alpha = 10;
sigma = linspace(0,1/min(alpha,1),251); kappa = linspace(0,2,251);
sigma = sigma(2:end); kappa = kappa(2:end);
cp = zeros(length(sigma),length(kappa));
cm = zeros(length(sigma),length(kappa));
cpTW = zeros(length(sigma),length(kappa));
cmTW = zeros(length(sigma),length(kappa));
guess = [];
for i = length(sigma):-1:1
    disp(i)
    if mod(i,2)==0
        ind = 1:length(kappa);
    else
        ind = length(kappa):-1:1;
    end
    for j = ind
        c0 = findlinearwavespeeds(sigma(i),c,alpha,kappa(j),exactflag);
        if abs(imag(c0(1)))>1e-8, c0(1) = 0; end
        if abs(imag(c0(2)))>1e-8, c0(2) = 0; end
        cp(i,j) = c0(1); cm(i,j) = c0(2);

        [cpTW0,lamp0,cmTW0,lamm0] = findTWspeed(sigma(i),c,alpha,kappa(j),guess);
        cpTW(i,j) = cpTW0; cmTW(i,j) = cmTW0;
        guess = [cpTW0 lamp0 cmTW0 lamm0];
    end
end

figure(1),clf
subplot(2,2,1)
surf(sigma,kappa,real(cp'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
zlabel('$c^+$','interpreter','latex')
if (ceil(log10(alpha))==log10(alpha))&&(alpha~=1)&&(alpha~=10)
    title(sprintf('$c=1$, $\\alpha = 10^{%i}$',log10(alpha)),'interpreter','latex')
else
    title(sprintf('$c=1$, $\\alpha = $%g',alpha),'interpreter','latex')
end
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
shading interp

subplot(2,2,2)
surf(sigma,kappa,real(cm'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
zlabel('$c^-$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
shading interp

subplot(2,2,3)
surf(sigma,kappa,real(cpTW'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
zlabel('$c_p^*$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
% zlim([1 2])
shading interp


subplot(2,2,4)
surf(sigma,kappa,real(cmTW'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
zlabel('$c_p$''$^{*}$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
% zlim([1 2])
shading interp