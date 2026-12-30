function [J,d] = jpke_jacobian_analytic2(k,theta,scenario,p)
% Closed-form local Jacobian of the (k,theta) real-distributional block.
% No finite differences; valid for linked or fixed-reference investment.
z=jpke_model_point(theta,scenario,p);
if ~z.validCore || ~isfinite(k) || theta<=0
    J=nan(2);d=struct();return;
end
mu=p.mu_theta;wage=1-p.pi_bar;
psiWth=-wage/(1+theta)^2;
psiMth=+wage/(1+theta)^2;
twth=-mu; tmth=p.zeta_m*mu; tcth=mu;
sTh=p.s_w*((1-z.tw)*psiWth-twth*z.psiW)+ ...
    p.s_m*((1-z.tm)*psiMth-tmth*z.psiM)-p.s_c*tcth*p.pi_bar;
tTh=twth*z.psiW+z.tw*psiWth+tmth*z.psiM+z.tm*psiMth+tcth*p.pi_bar;
NTh=NaN;DTh=NaN;iGTh=NaN;
switch lower(scenario.closure)
    case 'deficit'
        mode='linked';
        if isfield(scenario,'investment_mode') && ~isempty(scenario.investment_mode)
            mode=lower(char(scenario.investment_mode));
        end
        if strcmp(mode,'linked'), iGTh=p.rho_epsilon*mu;
        elseif strcmp(mode,'fixed_reference'), iGTh=0;
        else, error('Unknown investment mode: %s',mode);end
        NTh=(1+p.alpha_G)*iGTh-p.gamma*p.pi_bar*mu;
        DTh=sTh+tTh;
        uTh=(NTh*z.D-z.N*DTh)/z.D^2;
    case 'balanced'
        sGTh=p.sigma_G_eps*mu;
        NTh=-p.gamma*p.pi_bar*mu;
        DTh=sTh-p.alpha_G*(sGTh*z.tbar+z.sigmaG*tTh);
        uTh=(NTh*z.D-z.N*DTh)/z.D^2;
        iGTh=(sGTh*z.tbar+z.sigmaG*tTh)*z.u+z.sigmaG*z.tbar*uTh;
    otherwise
        error('Unknown closure');
end
gpTh=p.alpha_G*iGTh+p.beta*uTh-p.gamma*p.pi_bar*mu;
HTh=gpTh-(p.alpha_N+p.beta_T)*uTh-p.chi_G*iGTh;
Q=p.lambda_delta*z.u*k+z.OmegaEff-p.beta_M*z.u;
J=[z.H,k*HTh; theta*p.lambda_delta*z.u, ...
    Q+theta*((p.lambda_delta*k-p.beta_M)*uTh-p.phi*p.zeta_m*mu)];
d=struct('uTheta',uTh,'HTheta',HTh,'iGTheta',iGTh, ...
    'sbarTheta',sTh,'tbarTheta',tTh,'NTheta',NTh,'DTheta',DTh);
end
