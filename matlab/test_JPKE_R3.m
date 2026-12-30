function test_JPKE_R3()
% Non-destructive numerical unit/regression tests; run before run_JPKE_R3.
% MATLAB command: test_JPKE_R3
p=jpke_default_parameters();
sc0=struct('name','D0','closure','deficit','mu',0);
sc1=struct('name','D1','closure','deficit','mu',0.25);
p0=p;p0.mu_theta=0;p1=p;p1.mu_theta=.25;
r0=jpke_solve_scenario(sc0,p0,[0.005,2.5],false);
r1=jpke_solve_scenario(sc1,p1,[0.005,2.5],false);
assert(r0.found&&r1.found);
assert(abs(r0.y(2)-.1038489177)<2e-7);
assert(abs(r1.y(2)-.2795305042)<2e-7);
assert(abs(r1.z.u-.6735364722)<2e-7);
% Default investment mode must retain exactly the same R1 level.
scLinked=sc1;scLinked.investment_mode='linked';
zA=jpke_model_point(r1.y(2),sc1,p1);
zB=jpke_model_point(r1.y(2),scLinked,p1);
assert(abs(zA.iG-zB.iG)<1e-14&&abs(zA.u-zB.u)<1e-14);
% The tax-only mode must hold public investment at the R1 reference level.
scPure=sc1;scPure.investment_mode='fixed_reference';
for th=[.12,.2,.4,.7]
    z=jpke_model_point(th,scPure,p1);
    assert(abs(z.iG-.03)<1e-14);
end
% Verify exact stationarity-polynomial identities at off-root theta points.
for mu=[0,.25,.3,.5]
    pp=p;pp.mu_theta=mu;
    for s=1:3
        switch s
            case 1
                sc=struct('name','B','closure','balanced','mu',mu);
            case 2
                sc=struct('name','D','closure','deficit','mu',mu);
            otherwise
                sc=struct('name','P','closure','deficit','mu',mu, ...
                    'investment_mode','fixed_reference');
        end
        [coeff,info]=jpke_stationarity_polynomial(sc,pp);
        for th=[.05,.2,.8,1.4]
            z=jpke_model_point(th,sc,pp);
            Dnum=polyval(fliplr(info.DnumeratorAscending),th);
            numerator=polyval(coeff,th);
            if strcmp(sc.closure,'balanced')
                N=polyval(fliplr(info.NnumeratorAscending),th);
                predicted=N*numerator/Dnum;
            else
                predicted=numerator/Dnum;
            end
            assert(abs(predicted-z.H)<1e-9, ...
                'Stationarity polynomial mismatch for %s, theta %.2f',sc.name,th);
        end
    end
end
% Exhaustive polynomial roots, analytic Jacobian against finite differences.
for trial=1:3
    if trial==1,sc=sc0;pp=p0;
    elseif trial==2,sc=sc1;pp=p1;
    else,sc=scPure;pp=p1;end
    a=jpke_all_equilibria(sc,pp);
    for idx=a.admissibleIndices
        c=a.candidates(idx);
        assert(abs(c.residual)<1e-8);
        Jnum=jpke_numeric_jacobian2(c.k,c.theta,sc,pp);
        assert(max(abs(Jnum(:)-c.J2(:)))<1e-5);
    end
end
rootAuditD1=jpke_all_equilibria(sc1,p1);
assert(rootAuditD1.uniqueAdmissible);
% Verify an admissible stable pure-tax equilibrium and its Jacobian.
ppPure=p;ppPure.mu_theta=.30;scPure.mu=.30;
aPure=jpke_all_equilibria(scPure,ppPure);
assert(aPure.nAdmissible>=1);
assert(any([aPure.candidates(aPure.admissibleIndices).localStable]));
for idx=aPure.admissibleIndices
    c=aPure.candidates(idx);
    Jnum=jpke_numeric_jacobian2(c.k,c.theta,scPure,ppPure);
    assert(max(abs(Jnum(:)-c.J2(:)))<1e-5);
end
% Decomposition, quotient rule, three finite-difference step sizes.
channels=jpke_decompose_progressivity(r1,p1);
assert(channels.passed);
assert(abs(channels.rows(1).total-r1.mech.uEpsilon)<5e-6);
rn=jpke_revenue_neutral(r1,p);
assert(abs(channels.rows(2).total-rn.uEpsilon)<5e-6);
% Policy-switch intervention and sample trajectory.
sim=jpke_simulate_policy_switch(r0,r1,p,75);
assert(numel(sim.cases)==3);
assert(max(abs(sim.cases(2).Y(end,1:2)'-r1.y(1:2)))<1e-5);
assert(sim.cases(1).Y(end,2)>r1.y(2));
fprintf('PASS: original benchmark, polynomial roots, Jacobian, four channels, policy switch.\n');
end
