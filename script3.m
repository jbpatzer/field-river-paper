figure(3), clf
col = 'kbrgycm'; rng(0);
style = {'-','--',':'};
for c = 4
    alpha = 1; sigma = 1; kappa = 1;
    dzc = 1e-3;
    zc1 = 0; Hc1 = H(zc1,0,sigma,c,alpha,kappa);
    zc2 = dzc; Hc2 = H(zc2,0,sigma,c,alpha,kappa);
    while Hc1*Hc2>0
        zc1 = zc2; Hc1 = Hc2;
        zc2 = zc1+dzc; Hc2 = H(zc2,0,sigma,c,alpha,kappa);
    end
    k = linspace(0,3e-2,1001);
    z = zeros(size(k));
    z(1) = fzero(@(z0) H(z0,0,sigma,c,alpha,kappa),[zc1 zc2]);

    for i = 2:length(k)
        sol = fsolve(@(z) H2(z,k(i),sigma,c,alpha,kappa),[real(z(i-1)) imag(z(i-1))],optimset('display','off'));
        z(i) = sol(1)+1i*sol(2);
    end
    % om = z.^2-1+k.^2;
    % subplot(1,2,1)
    st = [col(ceil(7*rand())) style{ceil(3*rand())}];
    % plot(k,real(z),k,imag(z),st,'linewidth',2)
    plot(z,'b-','linewidth',2)
    hold on
    [~,~,~,~,~,~,z0,c0,D0] = findwavespeeds(sigma,c,alpha,kappa,guess,true);
    plot(z0+D0*k.^2,c0*k,'g--','linewidth',2)
    [~,~,~,~,~,~,z0,c0,D0] = findwavespeeds(sigma,c,alpha,kappa,guess,false);
    plot(z0+D0*k.^2,c0*k,'k-','linewidth',2)
    % subplot(1,2,2)
    % plot(k,real(om),st,'linewidth',2)
    % hold on
end
% subplot(1,2,1)
xlabel('Re(\zeta_0)')
ylabel('Im(\zeta_0)')
grid on
title(sprintf('$\\kappa =$%g, $\\sigma = $%g, $\\alpha = $%g, $c = $%g',kappa,sigma,alpha,c),'interpreter','latex')
set(gca,'fontsize',18)
legend('numerical','exact','fitted')
% 
% subplot(1,2,2)
% xlabel('k')
% ylabel('Re(\omega_0)')
% grid on
% title(sprintf('$\\kappa =$%g, $\\sigma = $%g, $\\alpha = $%g',kappa,sigma,alpha),'interpreter','latex')
% set(gca,'fontsize',18)

%%
function f = H(z,k,sigma,c,alpha,kappa)
f = (sigma+c*1i*k-k^2+1-z.^2).*z.*sin(alpha*z)-kappa*(c*1i*k-k^2+1-z.^2).*cos(alpha*z);
end

%%
function f = H2(z,k,sigma,c,alpha,kappa)
g = H(z(1)+1i*z(2),k,sigma,c,alpha,kappa);
f = [real(g) imag(g)];
end