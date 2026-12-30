function jpke_figure_phase_comparison(results,par,opt,figDir)
%JPKE_FIGURE_PHASE_COMPARISON Plot final manuscript F1 and F2 (D0, D1).
% Outputs vector PDFs only. No quiver or alternate raster panels.
% The calibrated equilibria, ODE paths and streamline algorithm are unchanged.

idxD0 = find(strcmp({results.name},'D0'),1);
idxD1 = find(strcmp({results.name},'D1'),1);
if isempty(idxD0) || isempty(idxD1) || ~results(idxD0).found || ~results(idxD1).found
    warning('Phase figures skipped: D0 and D1 admissible equilibria are required.');
    return;
end

idx = [idxD0 idxD1];

for q = 1:2
    r = results(idx(q));
    p = par; p.mu_theta = r.mu;
    sc = struct('name',r.name,'closure','deficit','mu',r.mu);
    yRef = r.y(1:2);

    %% Identical plotting window for quiver and streamlines
    kHalfMax = get_opt(opt,'phase2D_kHalfWidth',1.35);
    thHalfMax = get_opt(opt,'phase2D_thetaHalfWidth',0.35);
    centerMargin = get_opt(opt,'phase2D_centerMarginFrac',0.90);
    kLowerBound = get_opt(opt,'phase2D_kLowerBound',0.02);
    thetaLowerBound = get_opt(opt,'phase2D_thetaLowerBound',0.005);

    kHalfEff = min(kHalfMax,centerMargin*(yRef(1)-kLowerBound));
    thHalfEff = min(thHalfMax,centerMargin*(yRef(2)-thetaLowerBound));
    if ~(isfinite(kHalfEff) && kHalfEff>0)
        kHalfEff = max(0.05,0.25*yRef(1));
    end
    if ~(isfinite(thHalfEff) && thHalfEff>0)
        thHalfEff = max(0.025,0.25*yRef(2));
    end
    kRange = yRef(1) + kHalfEff*[-1 1];
    thetaRange = yRef(2) + thHalfEff*[-1 1];

    %% Identical normalized field for both graphical representations
    nk = 35; nth = 35;
    ks = linspace(kRange(1),kRange(2),nk);
    ths = linspace(thetaRange(1),thetaRange(2),nth);
    [KK,TT] = meshgrid(ks,ths);
    DK = nan(size(KK)); DT = nan(size(TT));
    for n = 1:numel(KK)
        dy = jpke_rhs2(0,[KK(n);TT(n)],sc,p);
        DK(n)=dy(1); DT(n)=dy(2);
    end
    speed = sqrt(DK.^2+DT.^2);
    DKq = DK./(speed+1e-12);
    DTq = DT./(speed+1e-12);
    DKq(~isfinite(DKq)) = 0;
    DTq(~isfinite(DTq)) = 0;

    %% Identical initial conditions and ODE trajectories
    nTraj = get_opt(opt,'phase2D_nTraj',12);
    radiusFrac = get_opt(opt,'phase2D_trajRadiusFrac',0.72);
    angles = linspace(0,2*pi,nTraj+1)'; angles(end)=[];
    kAvail = min(yRef(1)-kRange(1),kRange(2)-yRef(1));
    tAvail = min(yRef(2)-thetaRange(1),thetaRange(2)-yRef(2));
    kRadius = radiusFrac*max(kAvail,eps);
    tRadius = radiusFrac*max(tAvail,eps);
    Y0 = [yRef(1)+kRadius*cos(angles), yRef(2)+tRadius*sin(angles)];

    traj = cell(nTraj,1);
    odeOpt = odeset('RelTol',1e-8,'AbsTol',1e-10, ...
        'Events',@(t,y)local_boundary(t,y,kRange,thetaRange));
    for j=1:nTraj
        [~,yy] = ode45(@(t,y)jpke_rhs2(t,y,sc,p),[0 opt.Tmax],Y0(j,:)',odeOpt);
        traj{j}=yy;
    end

    %% Identical nullclines
    rootsK = jpke_roots_from_grid(@(th)local_H(th,sc,p), ...
        thetaRange(1),thetaRange(2),2000);
    thFine = linspace(thetaRange(1),thetaRange(2),1200);
    kTheta = nan(size(thFine));
    for n=1:numel(thFine)
        z=jpke_model_point(thFine(n),sc,p);
        if z.validCore
            kTheta(n)=(p.beta_M*z.u-z.OmegaEff)/(p.lambda_delta*z.u);
        end
    end
    good=isfinite(kTheta)&kTheta>kRange(1)&kTheta<kRange(2);

    %% The published streamline rendering only
    figS = figure('Color','w','Position',[80 80 1100 820]);
    hold on; box on; grid on;

    % STREAMSLICE rendering of the normalized model vector field.
    streamDensity = get_opt(opt,'phaseStreamDensity',1.25);
    hStream = streamslice(KK,TT,DKq,DTq,streamDensity);
    if ~isempty(hStream)
        set(hStream,'Color',[0.78 0.78 0.78], ...
            'LineWidth',0.80,'HandleVisibility','off');
    end

    [hKS,hTS] = local_draw_content(r,kRange,thetaRange,rootsK, ...
        thFine,kTheta,good,traj,Y0,nTraj,'streamlines');
    local_finish_axes(r,hKS,hTS,kRange,thetaRange,'streamlines');
    if opt.saveFigures
        % The final manuscript uses F1 (D0) and F2 (D1) only.
        exportgraphics(figS,fullfile(figDir,sprintf('F%d.pdf',q)), ...
            'ContentType','vector');
    end
    close(figS);
end
end

function [hK,hT]=local_draw_content(r,kRange,thetaRange,rootsK, ...
    thFine,kTheta,good,traj,Y0,nTraj,~)
hK = plot(NaN,NaN,'--','Color',[0.00 0.45 0.74], ...
    'LineWidth',2.3,'DisplayName','$\dot{k}=0$');
for rr=rootsK(:)'
    plot(kRange,[rr rr],'--','Color',[0.00 0.45 0.74], ...
        'LineWidth',2.3,'HandleVisibility','off');
end
hT=plot(kTheta(good),thFine(good),'--','Color',[0.85 0.33 0.10], ...
    'LineWidth',2.3,'DisplayName','$\dot{\theta}=0$');

cmap=lines(nTraj);
for j=1:nTraj
    yy=traj{j};
    plot(yy(:,1),yy(:,2),'LineWidth',1.45,'Color',cmap(j,:), ...
        'HandleVisibility','off');
    plot(Y0(j,1),Y0(j,2),'o','MarkerSize',5, ...
        'MarkerFaceColor',cmap(j,:),'MarkerEdgeColor','k', ...
        'HandleVisibility','off');
end
local_mark_equilibrium(r);
xlim(kRange); ylim(thetaRange);
end

function local_finish_axes(r,hK,hT,kRange,thetaRange,styleName)
xlabel('$k$','Interpreter','latex');
ylabel('$\theta$','Interpreter','latex');
if abs(r.mu)<1e-10
    title('Phase diagram with fixed progressivity $(k,\theta)$','Interpreter','latex');
else
    title('Phase diagram with anchored inequality-responsive progressivity $(k,\theta)$','Interpreter','latex');
end
if strcmp(styleName,'quiver')
    subtitle(sprintf('$\\mu_\\theta=%.2f$. Normalized quiver field.',r.mu), ...
        'Interpreter','latex');
else
    subtitle(sprintf('$\\mu_\\theta=%.2f$. Streamlines of the same normalized field.',r.mu), ...
        'Interpreter','latex');
end
legend([hK hT],'Location','northeast','Interpreter','latex');
xlim(kRange); ylim(thetaRange);
text(0.02,0.98, ...
    ['$s_w<s_m<s_c$ implies that higher within-labor inequality tends to raise leakages and lower utilization. ', ...
     'The fiscal rule may shift the real-distributional feedbacks and alter local stability.'], ...
    'Units','normalized','VerticalAlignment','top','Interpreter','latex', ...
    'BackgroundColor','w','Margin',3,'FontSize',10);
end

function v=local_H(th,sc,p)
z=jpke_model_point(th,sc,p);
if z.validCore, v=z.H; else, v=NaN; end
end

function local_mark_equilibrium(r)
if r.maxRealEig < -1e-7
    marker='p'; face=[0.05 0.45 0.15]; label='$E^*$ stable';
elseif det(r.J2)<0
    marker='s'; face=[0.90 0.25 0.20]; label='$E^*$ saddle';
else
    marker='o'; face=[0.95 0.65 0.10]; label='$E^*$ unstable';
end
plot(r.y(1),r.y(2),marker,'MarkerSize',11,'MarkerFaceColor',face, ...
    'MarkerEdgeColor','k','LineWidth',1.2,'HandleVisibility','off');
ax = gca;
xr = diff(xlim(ax)); yr = diff(ylim(ax));
xoff = 0.025*xr; yoff = 0.045*yr;
text(r.y(1)+xoff,r.y(2)+yoff,label,'Interpreter','latex','FontSize',10, ...
    'BackgroundColor','w','Margin',1.5);
end

function [value,isterminal,direction]=local_boundary(~,y,kRange,tRange)
value=min([y(1)-kRange(1),kRange(2)-y(1), ...
           y(2)-tRange(1),tRange(2)-y(2)]);
isterminal=1; direction=-1;
end

function v=get_opt(opt,name,default)
if isfield(opt,name), v=opt.(name); else, v=default; end
end
