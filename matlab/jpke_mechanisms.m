function m=jpke_mechanisms(theta,scenario,p)
h=p.fdStep*max(1,abs(theta)); eps0=p.epsilon_ref+p.mu_theta*(theta-p.theta_ref);
zp=jpke_model_point(theta+h,scenario,p,eps0,[]);
zm=jpke_model_point(theta-h,scenario,p,eps0,[]);
uThetaDirect=(zp.u-zm.u)/(2*h);
he=p.fdStep*max(1,abs(eps0));
zep=jpke_model_point(theta,scenario,p,eps0+he,[]);
zem=jpke_model_point(theta,scenario,p,eps0-he,[]);
uEps=(zep.u-zem.u)/(2*he);
z=jpke_model_point(theta,scenario,p);
tbarEps=(zep.tbar-zem.tbar)/(2*he);
rateEffect=z.u*tbarEps; baseEffect=z.tbar*uEps;
m=struct('uThetaDirect',uThetaDirect,'uEpsilon',uEps, ...
    'uEpsilonMu',uEps*p.mu_theta,'uThetaTotal',uThetaDirect+uEps*p.mu_theta, ...
    'revenueRateEffect',rateEffect,'revenueBaseEffect',baseEffect, ...
    'revenueTotalEffect',rateEffect+baseEffect);
end
