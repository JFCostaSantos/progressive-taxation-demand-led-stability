function jpke_figure_stability_maps(par,opt,figDir)
% Same categorical palette, dimensions, labels, contours, and annotations
% as the original submitted MATLAB script.

n=opt.mapGridN;
muGrid=linspace(0.00,0.60,n);
lambdaMax=max(0.12,1.25*par.lambda_delta);
lambdaGrid=linspace(0.005,lambdaMax,n);
alphaGrid=linspace(0.00,0.90,n);
classA=nan(numel(lambdaGrid),numel(muGrid));
maxReA=nan(size(classA));
classB=nan(numel(alphaGrid),numel(muGrid));
maxReB=nan(size(classB));

fprintf('\nComputing bifurcation-style stability maps...\n');
% The paper marker represents the responsive D1 calibration, not the
% fixed-progressivity D0 calibration stored in par.mu_theta by default.
pMarker=par; pMarker.mu_theta=opt.muResponsive;
[markerCode,markerMaxRe]=local_code(pMarker,opt.thetaSearch);
fprintf('  Responsive marker check: mu_theta=%.4f, max Re(lambda)=%.7g, class code=%d.\n', ...
    opt.muResponsive,markerMaxRe,markerCode);
if markerCode~=0
    warning(['The responsive baseline marker is not classified as stable. ', ...
        'Check parameter consistency and grid classification before recalibrating.']);
end
for il=1:numel(lambdaGrid)
    for im=1:numel(muGrid)
        p=par; p.lambda_delta=lambdaGrid(il); p.mu_theta=muGrid(im);
        [classA(il,im),maxReA(il,im)]=local_code(p,opt.thetaSearch);
    end
end
for ia=1:numel(alphaGrid)
    for im=1:numel(muGrid)
        p=par; p.alpha_G=alphaGrid(ia); p.mu_theta=muGrid(im);
        [classB(ia,im),maxReB(ia,im)]=local_code(p,opt.thetaSearch);
    end
end

cmapRegime=[0.93 0.55 0.10; 1.00 0.95 0.05; 0.82 0.82 0.82];
regimeTickLabels={'Stable','Saddle/unstable','No admissible eq.'};
fig=figure('Color','w','Position',[120 120 1420 590]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

nexttile(1); hold on; box on;
imagesc(muGrid,lambdaGrid,classA); set(gca,'YDir','normal');
colormap(gca,cmapRegime); caxis([-0.5 2.5]);
if any(isfinite(maxReA(:)))
    contour(muGrid,lambdaGrid,maxReA,[0 0],'k--','LineWidth',1.8);
end
plot(opt.muResponsive,par.lambda_delta,'kp','MarkerSize',11, ...
    'MarkerFaceColor','w','LineWidth',1.2);
xlabel('$\mu_\theta$','Interpreter','latex');
ylabel('$\lambda_\Delta$','Interpreter','latex');
title('(A) Fiscal response and relative bargaining','Interpreter','latex');
cbA=colorbar; cbA.Ticks=[0 1 2]; cbA.TickLabels=regimeTickLabels;
cbA.TickLabelInterpreter='latex'; cbA.Label.String='Local classification';
cbA.Label.Interpreter='latex';

nexttile(2); hold on; box on;
imagesc(muGrid,alphaGrid,classB); set(gca,'YDir','normal');
colormap(gca,cmapRegime); caxis([-0.5 2.5]);
if any(isfinite(maxReB(:)))
    contour(muGrid,alphaGrid,maxReB,[0 0],'k--','LineWidth',1.8);
end
plot(opt.muResponsive,par.alpha_G,'kp','MarkerSize',11, ...
    'MarkerFaceColor','w','LineWidth',1.2);
xlabel('$\mu_\theta$','Interpreter','latex');
ylabel('$\alpha_G$','Interpreter','latex');
title('(B) Fiscal response and crowding-in','Interpreter','latex');
cbB=colorbar; cbB.Ticks=[0 1 2]; cbB.TickLabels=regimeTickLabels;
cbB.TickLabelInterpreter='latex'; cbB.Label.String='Local classification';
cbB.Label.Interpreter='latex';

sgtitle('Bifurcation-style stability maps: parameter-space classifications','Interpreter','latex');
annotation(fig,'textbox',[0.54 0.01 0.43 0.055], ...
    'String','Dashed lines: $\max\Re(\lambda)=0$; white pentagram: responsive baseline ($\mu_\theta=0.25$).', ...
    'Interpreter','latex','EdgeColor','none','FontSize',10);
annotation(fig,'textbox',[0.08 0.01 0.43 0.055], ...
    'String','Colors: orange = stable; yellow = saddle/unstable; gray = no admissible equilibrium.', ...
    'Interpreter','latex','EdgeColor','none','FontSize',10);

if opt.saveFigures
    exportgraphics(fig,fullfile(figDir,'F3.pdf'),'ContentType','vector');
end
close(fig);
end

function [code,maxre]=local_code(p,range)
s=struct('name','tmp','closure','deficit','mu',p.mu_theta);
r=jpke_solve_scenario(s,p,range,false);
if ~r.found
    code=2; maxre=NaN;
elseif r.maxRealEig < -1e-7
    code=0; maxre=r.maxRealEig;
else
    code=1; maxre=r.maxRealEig;
end
end
