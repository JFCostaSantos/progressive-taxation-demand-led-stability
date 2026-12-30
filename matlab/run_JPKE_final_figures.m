%% run_JPKE_final_figures.m -- six figure PDFs used in the accepted manuscript
% Execute from any working directory:
%   addpath(fullfile(pwd, 'matlab'))
%   run_JPKE_final_figures
%
% This figure-only entrypoint produces precisely these six PDFs:
%   F1.pdf, F2.pdf, F3.pdf, F4a.pdf, F5b.pdf,
%   Figure_4_policy_switch.pdf
%
% Figures F1/F2: fixed and responsive D0/D1 phase portraits.
% F3: two-panel stability classification map.
% F4a/F5b: 3D critical-response surface and its filled contour.
% Figure_4_policy_switch: policy-switch counterfactual.
%
% All outputs go to a separate, git-ignored generated directory.
% The six committed PDFs in figures/ are preserved and NEVER overwritten.
% Computationally intensive parameter scans are necessary for F3-F5b.
% Exact pixel/byte identity depends on MATLAB version and renderer.
% MATLAB R2021a or later is recommended for plotting and exportgraphics().

close all;
here=fileparts(mfilename('fullpath'));
addpath(here);
projectRoot=fileparts(here);
figDir=fullfile(projectRoot,'outputs_final_figures');
if ~exist(figDir,'dir'), mkdir(figDir); end

% Never retain obsolete PDFs in the dedicated generated-output directory.
oldPDFs=dir(fullfile(figDir,'*.pdf'));
for i=1:numel(oldPDFs)
    delete(fullfile(figDir,oldPDFs(i).name));
end

opt=struct();
opt.saveFigures=true;
opt.saveTables=false;
opt.thetaSearch=[0.005,2.50];
opt.muResponsive=0.25;
opt.Tmax=500;
opt.mapGridN=241;
opt.surfaceGridN=21;
opt.surfaceMuGridN=21;
opt.figure3Style='both';
opt.phase2D_kHalfWidth=1.35;
opt.phase2D_thetaHalfWidth=0.35;
opt.phase2D_centerMarginFrac=0.90;
opt.phase2D_kLowerBound=0.02;
opt.phase2D_thetaLowerBound=0.005;
opt.phase2D_nTraj=12;
opt.phase2D_trajRadiusFrac=0.72;
opt.phaseStreamDensity=1.25;

p=jpke_default_parameters();
s0=struct('name','D0','closure','deficit','mu',0);
s1=struct('name','D1','closure','deficit','mu',opt.muResponsive);
p0=p; p0.mu_theta=0;
p1=p; p1.mu_theta=opt.muResponsive;
D0=jpke_solve_scenario(s0,p0,opt.thetaSearch,false);
D1=jpke_solve_scenario(s1,p1,opt.thetaSearch,false);
assert(D0.found&&D1.found,'Both D0 and D1 benchmarks must be admissible.');

% Final streamlines for the two regimes; never generate quiver variants.
jpke_figure_phase_comparison([D0;D1],p,opt,figDir);
% Classification map and the two critical-response representations.
jpke_figure_stability_maps(p,opt,figDir);
jpke_figure_critical_surface(p,opt,figDir);
% Counterfactual: the same D1 -> D0 simulation used for the paper.
sim=jpke_simulate_policy_switch(D0,D1,p,100);
jpke_figure_counterfactual_R3(sim,figDir);

expected={'F1.pdf','F2.pdf','F3.pdf','F4a.pdf','F5b.pdf', ...
    'Figure_4_policy_switch.pdf'};
actual=dir(fullfile(figDir,'*.pdf'));
assert(numel(actual)==numel(expected), ...
    'Unexpected number of generated PDFs: %d instead of 6.',numel(actual));
for i=1:numel(expected)
    assert(exist(fullfile(figDir,expected{i}),'file')==2, ...
        'Missing final figure: %s',expected{i});
end
fprintf('Generated all six final vector PDFs in %s\n',figDir);
