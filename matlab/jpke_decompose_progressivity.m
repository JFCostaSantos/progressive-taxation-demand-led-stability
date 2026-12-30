function out=jpke_decompose_progressivity(result,p)
% Four-channel LOCAL derivative at the SAME D1 reference point.
% Neutral schedule: tbase(theta,epsilon)=tbar_ref-epsilon*A(theta).
% This holds T/Y (not T/K) constant as epsilon changes at fixed theta.
if ~result.found || ~strcmpi(result.closure,'deficit')
    error('Use an admissible deficit-financed reference equilibrium (D1).');
end
th=result.y(2); eps0=result.z.epsilon; u0=result.z.u;
sc=struct('name','D1_decomp','closure','deficit','mu',result.mu, ...
    'investment_mode','linked');
p.mu_theta=result.mu;
z=jpke_model_point(th,sc,p);
assert(abs(u0-z.u)<1e-8,'Reference equilibrium inconsistent.');
A=p.pi_bar+p.zeta_m*z.psiM-z.psiW;
sBase=p.s_w*z.psiW+p.s_m*z.psiM+p.s_c*p.pi_bar;
sEps=p.s_w*z.psiW-p.zeta_m*p.s_m*z.psiM-p.s_c*p.pi_bar;
regimes={'Benchmark','Average-tax-rate-neutral'};
rows=struct('schedule',{},'publicInvestment',{},'savingRedistribution',{}, ...
    'taxLeakage',{},'profitability',{},'total',{},'directQuotient',{}, ...
    'fdDerivative',{},'sumResidual',{},'fdError',{},'averageRateDerivative',{});
for i=1:2
    neutral=(i==2);
    if neutral
        sDer=sEps+A*sBase;
        tDer=0;
        profitDer=-p.gamma*p.pi_bar*(1-A);
    else
        sDer=sEps;
        tDer=A;
        profitDer=-p.gamma*p.pi_bar;
    end
    invest=(1+p.alpha_G)*p.rho_epsilon/z.D;
    saving=-z.u*sDer/z.D;
    tax=-z.u*tDer/z.D;
    profitability=profitDer/z.D;
    total=invest+saving+tax+profitability;
    quotient=((1+p.alpha_G)*p.rho_epsilon+profitDer-z.u*(sDer+tDer))/z.D;
    steps=[1e-4,1e-5,1e-6];
    fd=zeros(size(steps));
    for j=1:numel(steps)
        h=steps(j);
        if neutral
            tp=z.tbar-(eps0+h)*A;
            tm=z.tbar-(eps0-h)*A;
        else
            tp=p.t;tm=p.t;
        end
        zp=jpke_model_point(th,sc,p,eps0+h,tp);
        zm=jpke_model_point(th,sc,p,eps0-h,tm);
        fd(j)=(zp.u-zm.u)/(2*h);
    end
    row=struct('schedule',regimes{i},'publicInvestment',invest, ...
        'savingRedistribution',saving,'taxLeakage',tax, ...
        'profitability',profitability,'total',total, ...
        'directQuotient',quotient,'fdDerivative',fd, ...
        'sumResidual',total-quotient, ...
        'fdError',max(abs(fd-quotient)), ...
        'averageRateDerivative',tDer);
    rows(i)=row; %#ok<AGROW>
end
out=struct('thetaReference',th,'epsilonReference',eps0, ...
    'uReference',z.u,'mu',p.mu_theta,'tbarReference',z.tbar, ...
    'A',A,'rows',rows, ...
    'passed',all(abs([rows.sumResidual])<1e-10) && ...
        all([rows.fdError]<1e-6));
end
