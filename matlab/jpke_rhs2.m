function dy=jpke_rhs2(~,y,scenario,p)
k=y(1); th=y(2); z=jpke_model_point(th,scenario,p);
if ~z.validCore || k<=0 || th<=0, dy=[NaN;NaN]; return; end
kdot=k*z.H;
thetadot=th*(p.lambda_delta*z.u*k + z.OmegaEff - p.beta_M*z.u);
dy=[kdot;thetadot];
end
