sigma = 1; kappa = 1; c = 4;
alpha = linspace(0.01,10,251);
cpe = zeros(size(alpha));
cpf = zeros(size(alpha));
cm = zeros(size(alpha));
cpTW = zeros(size(alpha));
cmTW = zeros(size(alpha));

guess = [3 1 -1 1];
for i = 1:length(alpha)
    [cpf(i),cpTW(i),cm(i),cmTW(i),lamp,lamm] = findwavespeeds(sigma,c,alpha(i),kappa,guess,false);
    [cpe(i),cpTW(i),cm(i),cmTW(i),lamp,lamm] = findwavespeeds(sigma,c,alpha(i),kappa,guess,true);
    guess = [cpe(i) lamp -cm(i) lamm];
end

figure(1)
plot(alpha,cpf,alpha,cpe,alpha,cpTW,alpha,(c+2*alpha)./(1+alpha),'linewidth',1.4)
xlabel('$\alpha$','interpreter','latex')
legend('$c^+, exact$','$c^+, fitted$','$c_p^*$','interpreter','latex')
set(gca,'fontsize',18)
title(sprintf('$c = %g$, $\\kappa =$%g, $\\sigma = $%g',c,kappa,sigma),'interpreter','latex')
grid on