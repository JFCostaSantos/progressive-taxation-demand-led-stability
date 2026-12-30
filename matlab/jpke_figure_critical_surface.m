function jpke_figure_critical_surface(par,opt,figDir)
% JPKE_FIGURE_CRITICAL_SURFACE
% Computes the critical policy response mu_theta^crit(lambda_delta,alpha_G)
% once and offers two visually consistent representations:
%   1) the original 3D surface;
%   2) a publication-oriented filled-contour heatmap.
%
% Select with:
%   opt.figure3Style = 'surface';
%   opt.figure3Style = 'contour';
%   opt.figure3Style = 'both';
%
% When 'both' is selected, the script exports two alternative versions of
% Figure 3 from the same numerical grid. They are alternatives for comparison,
% not additional substantive figures in the paper.

if ~isfield(opt,'figure3Style') || isempty(opt.figure3Style)
    style = 'both';
else
    style = lower(string(opt.figure3Style));
end

validStyles = ["surface","contour","both"];
if ~any(style == validStyles)
    error('opt.figure3Style must be ''surface'', ''contour'', or ''both''.');
end

n  = opt.surfaceGridN;
nm = opt.surfaceMuGridN;
lambdaMax = max(0.12,1.25*par.lambda_delta);
lambdaGrid = linspace(0.005,lambdaMax,n);
alphaGrid  = linspace(0.00,0.90,n);
muGrid     = linspace(0.00,0.80,nm);
muCrit     = nan(numel(alphaGrid),numel(lambdaGrid));

fprintf('Computing critical mu_theta surface/contour data...\n');
for ia = 1:numel(alphaGrid)
    fprintf('  alpha_G row %d/%d\n',ia,numel(alphaGrid));
    for il = 1:numel(lambdaGrid)
        for im = 1:numel(muGrid)
            p = par;
            p.alpha_G      = alphaGrid(ia);
            p.lambda_delta = lambdaGrid(il);
            p.mu_theta     = muGrid(im);
            s = struct('name','tmp','closure','deficit','mu',p.mu_theta);
            r = jpke_solve_scenario(s,p,opt.thetaSearch,false);
            if r.found && r.maxRealEig < 0
                muCrit(ia,il) = muGrid(im);
                break;
            end
        end
    end
end

[LL,AA] = meshgrid(lambdaGrid,alphaGrid);

% Save the common numerical object for reproducibility and later redesign.
if isfield(opt,'saveTables') && opt.saveTables
    save(fullfile(figDir,'Figure_3_critical_mu_data.mat'), ...
        'lambdaGrid','alphaGrid','muGrid','muCrit','LL','AA');
end

% Benchmark diagnostics used by both graphical versions.
muBenchmark = opt.muResponsive;
muCritBenchmark = interp2(LL,AA,muCrit,par.lambda_delta,par.alpha_G,'linear',NaN);
if isfinite(muCritBenchmark)
    benchmarkStable = muBenchmark >= muCritBenchmark;
    fprintf('Figure 3 benchmark: mu=%.4f, interpolated mu_crit=%.4f, stable-side=%d\n', ...
        muBenchmark,muCritBenchmark,benchmarkStable);
else
    benchmarkStable = false;
    fprintf('Figure 3 benchmark: mu_crit unavailable at the benchmark coordinates.\n');
end

%% Alternative 3A: original 3D surface
if style == "surface" || style == "both"
    figS = figure('Color','w','Position',[160 100 1050 800]);
    hold on; box on; grid on;

    surf(LL,AA,muCrit, ...
        'EdgeColor',[0.15 0.15 0.15], ...
        'LineWidth',0.35, ...
        'FaceAlpha',0.95);
    colormap(gca,parula);
    caxis([0 max(muGrid)]);

    cb = colorbar;
    cb.Label.String = '$\mu_\theta^{crit}$';
    cb.Label.Interpreter = 'latex';

    % Responsive-policy benchmark, not the fixed-progressivity calibration.
    plot3(par.lambda_delta,par.alpha_G,muBenchmark,'kp', ...
        'MarkerSize',12,'MarkerFaceColor','w','LineWidth',1.4, ...
        'DisplayName','Responsive benchmark');

    if isfinite(muCritBenchmark)
        plot3([par.lambda_delta par.lambda_delta], ...
              [par.alpha_G par.alpha_G], ...
              [muCritBenchmark muBenchmark], ...
              'k--','LineWidth',1.1,'HandleVisibility','off');
        plot3(par.lambda_delta,par.alpha_G,muCritBenchmark,'ko', ...
            'MarkerSize',5,'MarkerFaceColor','k','HandleVisibility','off');
    end

    xlabel('$\lambda_\Delta$','Interpreter','latex');
    ylabel('$\alpha_G$','Interpreter','latex');
    zlabel('$\mu_\theta^{crit}$','Interpreter','latex');
    title('(C) Critical inequality-responsive progressivity for local stability', ...
        'Interpreter','latex');
    subtitle(['Surface height and color indicate the minimum policy-response ', ...
        'intensity required for local stability'], ...
        'Interpreter','latex');
    view(42,28);
    camproj('perspective');
    set(gca,'Layer','top','FontSize',11);

    if opt.saveFigures
        exportgraphics(figS,fullfile(figDir, ...
            'F4a.pdf'),'ContentType','vector');
    end
    close(figS);
end

%% Alternative 3B: filled-contour heatmap (recommended for the paper)
if style == "contour" || style == "both"
    figH = figure('Color','w','Position',[170 110 1050 790]);
    ax = axes(figH);
    hold(ax,'on'); box(ax,'on');

    finiteVals = muCrit(isfinite(muCrit));
    if isempty(finiteVals)
        warning('Critical-mu contour skipped: the grid contains no finite critical values.');
        close(figH);
        return;
    end

    % A fixed common scale preserves comparability with the 3D version.
    nLevels = 16;
    levels = linspace(0,max(muGrid),nLevels+1);
    contourf(ax,LL,AA,muCrit,levels,'LineStyle','none');
    colormap(ax,parula);
    caxis(ax,[0 max(muGrid)]);

    % Subtle isolines add structure without overpowering the color field.
    lineLevels = linspace(0,max(muGrid),9);
    [C,hc] = contour(ax,LL,AA,muCrit,lineLevels, ...
        'LineColor',[0.92 0.92 0.92], ...
        'LineWidth',0.75);
    clabel(C,hc,'Color',[0.20 0.20 0.20], ...
        'FontSize',8,'LabelSpacing',320,'Interpreter','latex');

    % Dashed contour: combinations for which the chosen responsive rule is
    % exactly at the local-stability threshold.
    contour(ax,LL,AA,muCrit,[muBenchmark muBenchmark], ...
        'k--','LineWidth',1.8);

    % Mark the exact benchmark used in D1.
    plot(ax,par.lambda_delta,par.alpha_G,'kp', ...
        'MarkerSize',13,'MarkerFaceColor','w','LineWidth',1.5);

    cb = colorbar(ax);
    cb.Label.String = '$\mu_\theta^{crit}$';
    cb.Label.Interpreter = 'latex';

    xlabel(ax,'$\lambda_\Delta$','Interpreter','latex');
    ylabel(ax,'$\alpha_G$','Interpreter','latex');
    title(ax,'(C) Critical inequality-responsive progressivity for local stability', ...
        'Interpreter','latex');
    subtitle(ax,['Filled contours report $\mu_\theta^{crit}$; dashed line: ', ...
        '$\mu_\theta^{crit}=\mu_\theta^{D1}$; pentagram: responsive benchmark'], ...
        'Interpreter','latex');

    set(ax,'YDir','normal','Layer','top','FontSize',11);
    grid(ax,'off');
    axis(ax,'tight');

    % Small unobtrusive note clarifies the meaning of the dashed contour.
    if isfinite(muCritBenchmark)
        if benchmarkStable
            statusText = sprintf('Benchmark: \\mu_\\theta=%.2f \\geq \\mu_\\theta^{crit}\\approx%.2f', ...
                muBenchmark,muCritBenchmark);
        else
            statusText = sprintf('Benchmark: \\mu_\\theta=%.2f < \\mu_\\theta^{crit}\\approx%.2f', ...
                muBenchmark,muCritBenchmark);
        end
        text(ax,0.018,0.025,statusText, ...
            'Units','normalized','Interpreter','latex','FontSize',9, ...
            'BackgroundColor','w','Margin',4,'EdgeColor',[0.75 0.75 0.75], ...
            'VerticalAlignment','bottom');
    end

    if opt.saveFigures
        exportgraphics(figH,fullfile(figDir, ...
            'F5b.pdf'),'ContentType','vector');
    end
    close(figH);
end
end
