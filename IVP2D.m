function [cp,cm,xp,xm,tf] = IVP2D(sigma,c,alpha,kappa,Lx,Nx,dt,dtout,tend,plotflag,fps,moviefile,vstop,ictype,varargin)

time = tic;
warning('off','MATLAB:audiovideo:VideoWriter:mp4FramePadded')
if ~isempty(moviefile)
    set(gca,'nextplot','replacechildren');
    vid = VideoWriter(moviefile,'MPEG-4');
    vid.FrameRate = fps;
    vid.Quality = 100;
    open(vid);
else
    vid = [];
end

t = 0; x = linspace(0,Lx,Nx); tout = 0;
dt2 = 0.5*dt;

dx = x(2)-x(1); dx2 = dx^2;
Ny = max(ceil(alpha/dx),11);
y = linspace(0,alpha,Ny);
dy = y(2)-y(1); dy2 = dy^2; Nxy = Nx*Ny;

Mx = spdiags([ones(Nx,1) -2*ones(Nx,1) ones(Nx,1)]/dx2,[-1 0 1],Nx,Nx);
Mx(1,2) = 2*Mx(1,2); Mx(Nx,Nx-1) = 2*Mx(Nx,Nx-1);

My = spdiags([ones(Ny,1) -2*ones(Ny,1) ones(Ny,1)]/dy2,[-1 0 1],Ny,Ny);
My(1,2) = 2*My(1,2); My(Ny,Ny-1) = 2*My(Ny,Ny-1);

M = kron(speye(Ny,Ny),Mx) + kron(My,speye(Nx,Nx));

Mbc = spdiags([-3*ones(Nx,1) 4*ones(Nx,1) -ones(Nx,1) zeros(Nx,1)]/2/dy + kappa*[-ones(Nx,1) zeros(Nx,2) ones(Nx,1)],[0 Nx 2*Nx Nxy],Nx,Nxy+Nx);

IM = speye(Nxy)-dt2*M; 
IM = [Mbc; IM(Nx+1:end,:) sparse(Nxy-Nx,Nx)];

V = [spdiags(sigma*ones(Nx,1),0,Nx,Nxy) spdiags([c*ones(Nx,1)/2/dx -sigma*ones(Nx,1) -c*ones(Nx,1)/2/dx],[-1 0 1],Nx,Nx)];
IV = spdiags(ones(Nx,1),Nxy,Nx,Nxy+Nx)-dt2*V;
IV(1,:) = 0; IV(1,Nxy+1:Nxy+2) = [-1 1]/dx; 
IV(Nx,:) = 0; IV(Nx,Nxy+Nx-1:Nxy+Nx) = [-1 1]/dx; 

dM = decomposition([IM; IV]);

switch ictype
    case 1
        x0 = varargin{1}; w1 = varargin{2}; w2 = varargin{3}; u0 = varargin{4}; v0 = varargin{5};
        [~,X] = meshgrid(y,x);
        u = 0.5*u0*(-tanh((X-x0-0.5*w1)/w2)+tanh((X-x0+0.5*w1)/w2));
        v = 0.5*v0*(-tanh((x-x0-0.5*w1)/w2)+tanh((x-x0+0.5*w1)/w2))';
    case 2
        x0 = varargin{1}; y0 = varargin{2}; w = varargin{3}; u0 = varargin{4}; 
        [Y,X] = meshgrid(y,x);
        v = zeros(Nx,1);
        u = u0*exp(-((X-x0).^2+(Y-y0).^2)/w);
    otherwise
        error('Incorrect ictype')
end
u = u(:); z = [u; v];

figure(4),clf
solplot(u,v,x,y,Nx,Ny,t,kappa,sigma,c,moviefile,vid)

if nargout>2
    Nf = ceil(Lx/dt/max(2,c));
    xp = zeros(1,Nf); xm = zeros(1,Nf); tf = zeros(1,Nf); fcount = 1;
end

while (t<tend)&&(v(end)<1e-6)&&(v(1)<vstop)

    u(Nx+1:end) = 1./(1+(1./u(Nx+1:end)-1)*exp(-dt2));

    rhsu = u+dt2*M*u; rhsu(1:Nx) = 0;
    rhs = [rhsu; v+dt2*V*z];
    rhs(Nxy+1) = 0; rhs(end) = 0;

    z = dM \ rhs;
    u = z(1:Nxy); v = z(Nxy+1:end);

    u(Nx+1:end) = 1./(1+(1./u(Nx+1:end)-1)*exp(-dt2));

    t = t+dt; tout = tout+dt;

    if abs(tout-dtout)<1e-10
        if plotflag
            solplot(u,v,x,y,Nx,Ny,t,kappa,sigma,c,moviefile,vid)
        end
        tout = 0;
    end
    if (nargout>2)&&(t>5)
        [xp0,xm0] = findfronts(x,v);
        if ~isempty(xm0)
            xp(fcount) = xp0; xm(fcount) = xm0; tf(fcount) = t;
            fcount = fcount+1;
        end
    end
end
if nargout>2
    xp = xp(1:fcount-1); xm = xm(1:fcount-1); tf = tf(1:fcount-1);

    Nf = length(xp); Nhalf = ceil(0.5*Nf);
    if Nf>5
        coeffs = polyfit(tf(Nhalf:Nf),xp(Nhalf:Nf),1); cp = coeffs(1);
        coeffs = polyfit(tf(Nhalf:Nf),xm(Nhalf:Nf),1); cm = coeffs(1);
    else
        cm = []; cp = [];
    end
else
    cm = []; cp = [];
end

if ~isempty(moviefile)
    close(vid);
end

fprintf('Elapsed time = %5.2f minutes\n',toc(time)/60)

%%
function solplot(u,v,x,y,Nx,Ny,t,kappa,sigma,c,moviefile,vid)
figure(4)
subplot(2,1,1)
im=imagesc(x,y,reshape(u,Nx,Ny)');
im.Interpolation = 'bilinear';
set(gca,'YDir','normal')
title(sprintf('t = %2.2f',t))
xlabel('x'),ylabel('y')
grid on
set(gca,'FontSize',18)
co = colorbar;
co.Label.String = 'u';
clim([0 1])
if y(end)>x(end)/25
    axis image
end
subplot(2,1,2)
plot(x,u(1:Nx),x,u(end-Nx+1:end),x,v,'linewidth',1.8)
xlabel('x'),legend('u(x,0,t)','u(x,\alpha,t)','v(x,t)','Interpreter','latex')
ylim([0 max([1.1 u' v'])])
title(sprintf('$\\sigma = $ %2.2f, $c = $ %3.2f, $\\alpha = $ %3.2f, $\\kappa$ = %2.2f',sigma,c,y(end),kappa),'interpreter','latex')
grid on
set(gca,'FontSize',18)
drawnow
if ~isempty(moviefile)
    figure(4)
    writeVideo(vid,getframe(gcf));
end

%%
function [xp,xm] = findfronts(x,v)
v0 = 0.9; vf = 0.5;
[vmax,k] = max(v);
if vmax<v0
    xp = []; xm = [];
else
    pp = spline(x,v');
    try
        xm = fzero(@(x) ppval(pp,x)-vf,[x(1) x(k)]);
    catch
        xm = 0;
    end
    try
        xp = fzero(@(x) ppval(pp,x)-vf,[x(k) x(end)]);
    catch
        xp = 0;
    end
end