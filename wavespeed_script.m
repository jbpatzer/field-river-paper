format compact
exactflag = true;
c = 3; alpha = 0.1;
sigma = linspace(0.1,1.5/min(alpha,1),101); kappa = linspace(0.1,1.5/min(alpha,1),101);
cp = zeros(length(sigma),length(kappa));
cm = zeros(length(sigma),length(kappa));
cpTW = zeros(length(sigma),length(kappa));
cmTW = zeros(length(sigma),length(kappa));
for i = length(sigma):-1:1
    disp(i)
    if mod(i,2)==1
        ind = 1:length(kappa);
    else
        ind = length(kappa):-1:1;
    end
    for j = ind
        [cp(i,j),cpTW(i,j),cm(i,j),cmTW(i,j),lamp,lamm] = findwavespeeds(sigma(i),c,alpha,kappa(j));
    end
end

figure(1),clf


if alpha<1
    Nf = 3;
    [S,K] = meshgrid(sigma,kappa);
    rho = S*alpha./K;
    subplot(2,3,3)
    surf(sigma,kappa,(c+2*rho)./(1+rho))
    xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
    zlabel('$\alpha \ll 1$ asymptotic','interpreter','latex')
    zlim([min(2,c) max(c,2)])
    % zlabel('$c_p^*$','interpreter','latex')
    set(gca,'Fontsize',18)
    set(gca,'YDir','normal')
    shading interp
    subplot(2,3,6)
    surf(sigma,kappa,(c-2*rho)./(1+rho))
    zlim([min(-2,c-2) max(c+0.1,2)])
    xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
    % zlabel('$c_p^*$','interpreter','latex')
    set(gca,'Fontsize',18)
    set(gca,'YDir','normal')
    zlabel('$\alpha \ll 1$ asymptotic','interpreter','latex')
    shading interp
else
    Nf = 2;
end

subplot(2,Nf,1)
surf(sigma,kappa,real(cp'))
zlim([min(2,c) max(c,2)])
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
zlabel('$c^+$','interpreter','latex')
if (ceil(log10(alpha))==log10(alpha))&&(alpha~=1)&&(alpha~=10)
    title(sprintf('$c = %g$, $\\alpha = 10^{%i}$',c,log10(alpha)),'interpreter','latex')
else
    title(sprintf('$c = %g$, $\\alpha = $%g',3,alpha),'interpreter','latex')
end
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
shading interp

subplot(2,Nf,Nf+1)
surf(sigma,kappa,real(cm'))
zlim([min(-2,c-2) max(c+0.1,2)])
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
zlabel('$c^-$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
shading interp

subplot(2,Nf,2)
surf(sigma,kappa,real(cpTW'))
zlim([min(2,c) max(c,2)])
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
zlabel('$c_p^*$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
shading interp


subplot(2,Nf,Nf+2)
surf(sigma,kappa,real(cmTW'))
zlim([min(-2,c-2) max(c+0.1,2)])
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
zlabel('$c_p$''$^{*}$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
shading interp


figure(2),clf
subplot(1,2,1)
surf(sigma,kappa,real(cp'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
% zlabel('$c^+$','interpreter','latex')
if (ceil(log10(alpha))==log10(alpha))&&(alpha~=1)&&(alpha~=10)
    title(sprintf('$c = %g$, $\\alpha = 10^{%i}$',c,log10(alpha)),'interpreter','latex')
else
    title(sprintf('$c = %g$, $\\alpha = $%g',3,alpha),'interpreter','latex')
end
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
shading interp

hold on

surf(sigma,kappa,real(cpTW'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
% zlabel('$c_p^*$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
shading interp

if alpha<1
    surf(sigma,kappa,(c+2*rho)./(1+rho))
    xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
    % zlabel('$c_p^*$','interpreter','latex')
    set(gca,'Fontsize',18)
    set(gca,'YDir','normal')
    shading interp
end


subplot(1,2,2)

surf(sigma,kappa,real(cm'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
% zlabel('$c^-$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
shading interp

hold on

surf(sigma,kappa,real(cmTW'))
xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
% zlabel('$c_p$''$^{*}$','interpreter','latex')
set(gca,'Fontsize',18)
set(gca,'YDir','normal')
shading interp

if alpha<1
    surf(sigma,kappa,(c-2*rho)./(1+rho))
    xlabel('$\sigma$','interpreter','latex'), ylabel('$\kappa$','interpreter','latex')
    % zlabel('$c_p^*$','interpreter','latex')
    set(gca,'Fontsize',18)
    set(gca,'YDir','normal')
    shading interp
end