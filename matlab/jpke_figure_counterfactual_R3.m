function jpke_figure_counterfactual_R3(sim,outputDir)
% Final counterfactual figure: publication-format vector PDF only.
% No EPS/PNG variants are generated.
if ~exist(outputDir,'dir'),mkdir(outputDir);end
cc=sim.cases;
% Limit the DISPLAY horizon for readable divergence; ODE results are retained
% in full through the first economic-domain exit or requested Tmax.
plotHorizon=min(20,sim.TmaxRequested);
[tt0,yy0]=local_clip(cc(1).time,cc(1).Y,plotHorizon);
[tt1,yy1]=local_clip(cc(2).time,cc(2).Y,plotHorizon);
colorD0=[0.82 0.35 0.13];colorD1=[0.08 0.36 0.67];
fig=figure('Color','w','Position',[100 100 1180 430]);
subplot(1,2,1);hold on;box on;grid on;
h0=plot(yy0(:,1),yy0(:,2),'-','Color',colorD0,'LineWidth',2.0);
h1=plot(yy1(:,1),yy1(:,2),'-','Color',colorD1,'LineWidth',2.0);
plot(sim.D0Equilibrium(1),sim.D0Equilibrium(2),'s','MarkerSize',9, ...
    'MarkerFaceColor','w','MarkerEdgeColor',colorD0,'LineWidth',1.5);
plot(sim.D1Equilibrium(1),sim.D1Equilibrium(2),'o','MarkerSize',9, ...
    'MarkerFaceColor',colorD1,'MarkerEdgeColor','k','LineWidth',0.9);
plot(sim.initialState(1),sim.initialState(2),'k.','MarkerSize',15);
xlabel('$k$','Interpreter','latex');ylabel('$\theta$','Interpreter','latex');
title('(a) Counterfactual phase path','Interpreter','latex');
legend([h0,h1],{'Switch to fixed progressivity (D0)', ...
    'Retain responsive progressivity (D1)'},'Location','best','Box','off');
subplot(1,2,2);hold on;box on;grid on;
plot(tt0,yy0(:,2),'-','Color',colorD0,'LineWidth',2.0);
plot(tt1,yy1(:,2),'-','Color',colorD1,'LineWidth',2.0);
if cc(1).terminatedByEvent && cc(1).time(end)<=plotHorizon
    tstop=cc(1).time(end);ystop=cc(1).Y(end,2);
    plot(tstop,ystop,'x','Color',colorD0,'MarkerSize',9,'LineWidth',1.7);
end
xlabel('Model time');ylabel('$\theta(t)$','Interpreter','latex');
title('(b) Distributional trajectory','Interpreter','latex');
xlim([0,plotHorizon]);
set(findall(fig,'Type','axes'),'FontSize',11,'LineWidth',0.75,'TickDir','out');
set(fig,'PaperPositionMode','auto');
exportgraphics(fig,fullfile(outputDir,'Figure_4_policy_switch.pdf'), ...
    'ContentType','vector');
close(fig);
end

function [tt,yy]=local_clip(t,y,Tshow)
mask=t<=Tshow;tt=t(mask);yy=y(mask,:);
if t(end)>Tshow && tt(end)<Tshow
    yy(end+1,:)=interp1(t,y,Tshow,'linear'); %#ok<AGROW>
    tt(end+1,1)=Tshow; %#ok<AGROW>
end
end
