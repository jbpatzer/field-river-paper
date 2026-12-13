function [cp, lamp, cm, lamm] = findTWspeed(sigma,c,alpha,kappa,guess)
if isempty(guess), guess = [1 1 -1 -1]; end
options = optimoptions('fsolve','display','off');
x = fsolve(@(x) fn(x,sigma,c,alpha,kappa),guess(1:2),options);
cp = x(1); lamp = x(2);
x = fsolve(@(x) fn(x,sigma,c,alpha,kappa),guess(3:4),options);
cm = x(1); lamm = x(2);

%%
function f = fn(x,sigma,c,alpha,kappa)
cp = x(1); lam = x(2);
f = [F(cp,lam,sigma,c,alpha,kappa); dF(cp,lam,sigma,c,alpha,kappa)]/min(alpha,1);

%%
function f = gam(cp,lam)
f = sqrt(lam^2-cp*lam+1);

%%
function f = F(cp,lam,sigma,c,alpha,kappa)
g = gam(cp,lam);
f = g.*tan(alpha*g)-kappa*(1+sigma./((c-cp)*lam-sigma));

%%
function f = dF(cp,lam,sigma,c,alpha,kappa)
g = gam(cp,lam);
f = (lam-0.5*cp)*(tan(alpha*g)./g+alpha./cos(alpha*g).^2)+sigma*kappa*(c-cp)./((c-cp)*lam-sigma).^2;