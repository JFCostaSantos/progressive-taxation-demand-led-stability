%% run_JPKE_R3.m - numerical replication of the manuscript
% MATLAB R2019b+ recommended (tables, ode45, export using EPS/print).
% Existing R1 figures 1--3 and original results are NEVER overwritten.
clear; close all; clc;
here=fileparts(mfilename('fullpath')); addpath(here);
projectRoot=fileparts(here);
referenceDir=fullfile(projectRoot,'data','benchmarks');
outDir=fullfile(projectRoot,'outputs_R3');
tabDir=fullfile(outDir,'tables');figDir=fullfile(outDir,'figures');
if ~exist(outDir,'dir'),mkdir(outDir);end
if ~exist(tabDir,'dir'),mkdir(tabDir);end
if ~exist(figDir,'dir'),mkdir(figDir);end
p=jpke_default_parameters();
% Original D0 and D1; no modification of the submitted benchmark.
sc0=struct('name','D0','closure','deficit','mu',0);
sc1=struct('name','D1','closure','deficit','mu',0.25);
p0=p;p0.mu_theta=0;p1=p;p1.mu_theta=0.25;
D0=jpke_solve_scenario(sc0,p0,[0.005,2.5],false);
D1=jpke_solve_scenario(sc1,p1,[0.005,2.5],false);
assert(D0.found&&D1.found,'The original D0/D1 must be reproducible.');
% Confirm original results using submitted full-precision CSV values.
Tref=readtable(fullfile(referenceDir,'Table_A_steady_states.csv'));
refMetrics={'thetaStar','epsilonStar','uStar','kStar','employmentStar', ...
    'gpStar','bStar'};
maxBaselineError=0;
for j=1:numel(refMetrics)
    key=refMetrics{j};ii=find(strcmp(Tref.Metric,key),1);
    assert(~isempty(ii),'Reference CSV lacks %s',key);
    switch key
        case 'thetaStar',vals=[D0.y(2),D1.y(2)];
        case 'epsilonStar',vals=[D0.z.epsilon,D1.z.epsilon];
        case 'uStar',vals=[D0.z.u,D1.z.u];
        case 'kStar',vals=[D0.y(1),D1.y(1)];
        case 'employmentStar',vals=[D0.z.u*D0.y(1),D1.z.u*D1.y(1)];
        case 'gpStar',vals=[D0.z.gp,D1.z.gp];
        case 'bStar',vals=[D0.y(3),D1.y(3)];
    end
    maxBaselineError=max(maxBaselineError,max(abs(vals-[Tref.D0(ii),Tref.D1(ii)])));
end
assert(maxBaselineError<2e-6,'R1 regression mismatch. Largest difference %g',maxBaselineError);
% Independently enumerate roots, not just bracketed roots on an arbitrary grid.
rootD0=jpke_all_equilibria(sc0,p0);
rootD1=jpke_all_equilibria(sc1,p1);
assert(rootD0.nAdmissible>=1 && rootD1.nAdmissible>=1);
assert(any(abs([rootD1.candidates(rootD1.admissibleIndices).theta]-D1.y(2))<1e-5));
fprintf('R1 regression passed: maximum absolute discrepancy %.3g.\n',maxBaselineError);
fprintf('All-root audit: D0=%d and D1=%d admissible steady states.\n', ...
    rootD0.nAdmissible,rootD1.nAdmissible);

% Four channels under benchmark and average-tax-rate-neutral schedule.
channels=jpke_decompose_progressivity(D1,p1);
assert(channels.passed,'Four-channel analytic/finite-difference validation failed.');
rows=channels.rows;
Tchannels=table({rows(1).schedule;rows(2).schedule}, ...
    [rows.publicInvestment]',[rows.savingRedistribution]', ...
    [rows.taxLeakage]',[rows.profitability]',[rows.total]', ...
    'VariableNames',{'Schedule','PublicInvestment', ...
    'SavingRedistribution','TaxLeakage','Profitability','Total'});
writetable(Tchannels,fullfile(tabDir,'R3_four_channels_full_precision.csv'));

% Pure-tax rule at two representative coefficients and scanned mu range.
muExamples=[0.30,0.50];pureAudits=cell(size(muExamples));
for i=1:numel(muExamples)
    pp=p;pp.mu_theta=muExamples(i);
    sc=struct('name',sprintf('Pure_%03d',round(100*muExamples(i))), ...
        'closure','deficit','mu',pp.mu_theta, ...
        'investment_mode','fixed_reference');
    pureAudits{i}=jpke_all_equilibria(sc,pp);
    fprintf('Tax-only mu=%.2f: %d admissible roots, %d stable.\n', ...
        pp.mu_theta,pureAudits{i}.nAdmissible, ...
        sum(arrayfun(@(x)x.localStable, ...
        pureAudits{i}.candidates(pureAudits{i}.admissibleIndices))));
end
muGrid=unique(sort([linspace(0,1,501),muExamples,0.25]));
scan=jpke_scan_tax_only(p,muGrid);
Tscan=table(scan.mu,scan.nAdmissible,scan.nStable,scan.stable, ...
    scan.theta,scan.u,scan.k,scan.employment,scan.epsilon,scan.b, ...
    scan.trace,scan.determinant,scan.maxRealEigenvalue, ...
    'VariableNames',{'Mu','NumAdmissible','NumStable','AnyStable', ...
    'Theta','U','K','Employment','Epsilon','Debt', ...
    'Trace','Determinant','MaxRealEigenvalue'});
writetable(Tscan,fullfile(tabDir,'R3_tax_only_scan_full_precision.csv'));

% Compact comparison (D0,D1,Pure .30,Pure .50) for article revision.
scNames={'D0';'D1';'Tax-only 0.30';'Tax-only 0.50'};
baseRows={rootD0,rootD1,pureAudits{1},pureAudits{2}};
Mu=[0;0.25;0.30;0.50];
Theta=nan(4,1);U=Theta;K=Theta;Employment=Theta;Debt=Theta;
PublicInvestment=Theta;Trace=Theta;Determinant=Theta;MaxRealEigenvalue=Theta;
Admissible=false(4,1);Classification=cell(4,1);
NumAdmissible=zeros(4,1);NumStable=zeros(4,1);
UThetaDirect=nan(4,1);UEpsilonMu=nan(4,1);
UThetaTotal=nan(4,1);PublicInvestmentTheta=nan(4,1);
ManagerialTaxCompression=nan(4,1);HTheta=nan(4,1);
PrimaryDeficit=nan(4,1);
for i=1:4
    a=baseRows{i};Admissible(i)=a.nAdmissible>0;
    NumAdmissible(i)=a.nAdmissible;
    NumStable(i)=sum(arrayfun(@(v)v.localStable, ...
        a.candidates(a.admissibleIndices)));
    if Admissible(i)
        cs=a.candidates(a.admissibleIndices);
        [~,ix]=min([cs.maxRealEigenvalue]);c=cs(ix);
        Theta(i)=c.theta;U(i)=c.z.u;K(i)=c.k;
        Employment(i)=c.z.u*c.k;Debt(i)=c.b;
        PublicInvestment(i)=c.z.iG;Trace(i)=c.trace;
        Determinant(i)=c.determinant;
        MaxRealEigenvalue(i)=c.maxRealEigenvalue;
        pp=p;pp.mu_theta=Mu(i);
        m=jpke_mechanisms(c.theta,a.scenario,pp);
        [~,deriv]=jpke_jacobian_analytic2(c.k,c.theta,a.scenario,pp);
        UThetaDirect(i)=m.uThetaDirect;
        UEpsilonMu(i)=m.uEpsilonMu;
        UThetaTotal(i)=m.uThetaTotal;
        PublicInvestmentTheta(i)=deriv.iGTheta;
        ManagerialTaxCompression(i)=-pp.phi*pp.zeta_m*pp.mu_theta;
        HTheta(i)=deriv.HTheta;
        PrimaryDeficit(i)=c.z.primaryDeficit;
        if c.localStable,Classification{i}='stable';
        elseif c.determinant<0,Classification{i}='saddle';
        else,Classification{i}='unstable';end
    else
        Classification{i}='inadmissible';
    end
end
Tscenario=table(scNames,Mu,Theta,U,K,Employment,Debt,PublicInvestment, ...
    Trace,Determinant,MaxRealEigenvalue,Admissible,Classification, ...
    NumAdmissible,NumStable,UThetaDirect,UEpsilonMu,UThetaTotal, ...
    PublicInvestmentTheta,ManagerialTaxCompression,HTheta,PrimaryDeficit, ...
    'VariableNames',{'Scenario','Mu','Theta','U','K','Employment','Debt', ...
    'PublicInvestment','Trace','Determinant','MaxRealEigenvalue', ...
    'Admissible','Classification','NumAdmissible','NumStable', ...
    'UThetaDirect','UEpsilonMu','UThetaTotal','PublicInvestmentTheta', ...
    'ManagerialTaxCompression','HTheta','PrimaryDeficit'});
writetable(Tscenario,fullfile(tabDir,'R3_scenario_comparison_full_precision.csv'));
jpke_R3_export_latex_tables(Tscenario,Tchannels,tabDir);

% Dynamics initialized exactly at stable D1 equilibrium.
sim=jpke_simulate_policy_switch(D0,D1,p,100);
jpke_figure_counterfactual_R3(sim,figDir);
for i=1:numel(sim.cases)
    C=sim.cases(i);
    fprintf('%s: last t=%.3f; stop=%s, theta_end=%.4f.\n', ...
        C.name,C.time(end),C.eventName,C.Y(end,2));
end

% Differential QA of analytic Jacobian (including fixed investment mode).
maxJacError=0;
qaAudits={rootD0,rootD1,pureAudits{1},pureAudits{2}};
for j=1:numel(qaAudits)
    a=qaAudits{j};pp=p;pp.mu_theta=a.mu;sc=a.scenario;
    for ii=a.admissibleIndices(:)'
        c=a.candidates(ii);
        Jfd=jpke_numeric_jacobian2(c.k,c.theta,sc,pp);
        maxJacError=max(maxJacError,max(abs(c.J2(:)-Jfd(:))));
    end
end
assert(maxJacError<1e-5,'Analytic/numeric Jacobian mismatch: %g',maxJacError);

save(fullfile(outDir,'JPKE_R3_results.mat'),'p','D0','D1','rootD0','rootD1', ...
    'pureAudits','scan','channels','sim','Tscan','Tscenario','Tchannels', ...
    'maxBaselineError','maxJacError');
fp=fopen(fullfile(outDir,'R3_validation_log.txt'),'w');
assert(fp>0);
fprintf(fp,'R1 regression maximum difference: %.14g\n',maxBaselineError);
fprintf(fp,'Jacobian maximum difference: %.14g\n',maxJacError);
fprintf(fp,'D1 admissible roots: %d\n',rootD1.nAdmissible);
fprintf(fp,'D1 unique admissible: %d\n',rootD1.uniqueAdmissible);
fprintf(fp,'Four-channel sum/finite-diff check: %d\n',channels.passed);
fprintf(fp,'Tax-only stable intervals on scanned [0,1] domain:\n');
for j=1:size(scan.stableIntervals,1)
    fprintf(fp,'  (%.12g, %.12g)\n',scan.stableIntervals(j,:));
end
for j=1:numel(sim.cases)
    C=sim.cases(j);
    fprintf(fp,'%s: last t=%.12g, event=%s\n',C.name,C.time(end),C.eventName);
end
fclose(fp);
fprintf('\nR3 done. Outputs: %s\n',outDir);
