function z = jpke_model_point(theta,scenario,p,epsilonOverride,tOverride)
% Computes all short-run objects at a given theta.
if nargin < 4 || isempty(epsilonOverride)
    epsv = p.epsilon_ref + p.mu_theta*(theta-p.theta_ref);
else
    epsv = epsilonOverride;
end
if nargin < 5 || isempty(tOverride), tbase = p.t; else, tbase = tOverride; end

z = jpke_empty_model_point();
z.theta = theta; z.epsilon = epsv;
if ~(isfinite(theta) && theta>0 && isfinite(epsv)), return; end

psiW = (1-p.pi_bar)/(1+theta);
psiM = theta*(1-p.pi_bar)/(1+theta);
tw = tbase-epsv; tm = tbase+p.zeta_m*epsv; tc = tbase+epsv;
sbar = p.s_w*(1-tw)*psiW + p.s_m*(1-tm)*psiM + p.s_c*(1-tc)*p.pi_bar;
tbar = tw*psiW + tm*psiM + tc*p.pi_bar;

z.psiW=psiW; z.psiM=psiM; z.tw=tw; z.tm=tm; z.tc=tc;
z.sbar=sbar; z.tbar=tbar;
z.sigmaG=NaN; z.iG=NaN; z.currentSpending=NaN;

switch lower(scenario.closure)
    case 'balanced'
        sigmaG = p.sigma_G0 + p.sigma_G_eps*epsv;
        N = p.alpha_p + p.gamma*(1-tc)*p.pi_bar;
        D = sbar - p.beta - p.alpha_G*sigmaG*tbar;
        u = N/D;
        iG = sigmaG*tbar*u;
        gC = (1-sigmaG)*tbar*u;
        gp = p.alpha_p + p.alpha_G*iG + p.beta*u + p.gamma*(1-tc)*p.pi_bar;
        primaryDeficit = 0;
        z.sigmaG=sigmaG; z.iG=iG; z.currentSpending=gC;
    case 'deficit'
        % R3: optional tax-only counterfactual. Default reproduces R1 exactly.
        investmentMode = 'linked';
        if isfield(scenario,'investment_mode') && ~isempty(scenario.investment_mode)
            investmentMode = lower(char(scenario.investment_mode));
        end
        switch investmentMode
            case 'linked'
                iG = p.iG0 + p.rho_epsilon*epsv;
            case 'fixed_reference'
                iG = p.iG0 + p.rho_epsilon*p.epsilon_ref;
            otherwise
                error('Unknown deficit investment mode: %s',investmentMode);
        end
        N = p.alpha_p + p.alpha_G*iG + p.gamma*(1-tc)*p.pi_bar + p.gbar + iG;
        D = sbar + tbar - p.beta;
        u = N/D;
        gp = p.alpha_p + p.alpha_G*iG + p.beta*u + p.gamma*(1-tc)*p.pi_bar;
        primaryDeficit = p.gbar+iG-tbar*u;
        z.iG=iG; z.currentSpending=p.gbar;
    otherwise
        error('Unknown closure: %s',scenario.closure);
end

z.N=N; z.D=D; z.u=u; z.gp=gp; z.revenue=tbar*u;
z.primaryDeficit=primaryDeficit;
z.netInterest=(1-p.t_b)*p.r_b;
z.domarMargin=gp-z.netInterest;
z.lambdaDebt=z.netInterest-gp;
z.OmegaEff=p.Omega0-p.phi*p.zeta_m*epsv;
z.H=gp-(p.alpha_N+p.beta_T)*u-p.chi_G*z.iG;
z.validCore = all(isfinite([N,D,u,gp])) && D>0 && u>0;
end

function z = jpke_empty_model_point()
fields = {'theta','epsilon','psiW','psiM','tw','tm','tc','sbar','tbar', ...
    'sigmaG','iG','currentSpending','N','D','u','gp','revenue', ...
    'primaryDeficit','netInterest','domarMargin','lambdaDebt','OmegaEff','H'};
for i=1:numel(fields), z.(fields{i})=NaN; end
z.validCore=false;
end
