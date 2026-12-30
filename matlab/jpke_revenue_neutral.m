function out=jpke_revenue_neutral(result,par)
% Revenue-neutral comparative statics at the reported steady state.
% The baseline tax t is adjusted after each perturbation so that the
% income-share-weighted average tax rate remains equal to tbar*.
out=jpke_empty_revenue_neutral();
if ~result.found, return; end

th=result.y(2);
eps0=result.z.epsilon;
tbarTarget=result.z.tbar;
sc=struct('name',[result.name '_RN'],'closure',result.closure,'mu',result.mu);
p=par; p.mu_theta=result.mu;

% Point-consistent revenue-neutral baseline.
t0=local_t_for_target(th,eps0,tbarTarget,p);
z0=jpke_model_point(th,sc,p,eps0,t0);
out.valid=local_valid(z0);
out.u=z0.u; out.tBase=t0; out.tw=z0.tw; out.tm=z0.tm; out.tc=z0.tc;
if ~out.valid, return; end

% Effect of progressivity holding theta and the average tax rate fixed.
he=p.fdStep*max(1,abs(eps0));
ep=eps0+he; em=eps0-he;
tp=local_t_for_target(th,ep,tbarTarget,p);
tm=local_t_for_target(th,em,tbarTarget,p);
zep=jpke_model_point(th,sc,p,ep,tp);
zem=jpke_model_point(th,sc,p,em,tm);
out.uEpsilon=(zep.u-zem.u)/(2*he);

% Direct theta effect holding epsilon and the average tax rate fixed.
hth=p.fdStep*max(1,abs(th));
thp=th+hth; thm=th-hth;
ttp=local_t_for_target(thp,eps0,tbarTarget,p);
ttm=local_t_for_target(thm,eps0,tbarTarget,p);
zthp=jpke_model_point(thp,sc,p,eps0,ttp);
zthm=jpke_model_point(thm,sc,p,eps0,ttm);
out.uThetaDirect=(zthp.u-zthm.u)/(2*hth);
out.uEpsilonMu=out.uEpsilon*p.mu_theta;
out.uThetaTotal=out.uThetaDirect+out.uEpsilonMu;
out.valid=out.valid && local_valid(zep) && local_valid(zem) && ...
    local_valid(zthp) && local_valid(zthm);
end

function tbase=local_t_for_target(theta,epsv,target,p)
psiW=(1-p.pi_bar)/(1+theta);
psiM=theta*(1-p.pi_bar)/(1+theta);
A=p.pi_bar+p.zeta_m*psiM-psiW;
tbase=target-epsv*A;
end

function ok=local_valid(z)
ok=z.validCore && z.tw>0 && z.tw<z.tm && z.tm<z.tc && z.tc<1 && z.u<1;
end
