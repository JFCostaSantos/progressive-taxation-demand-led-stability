function [value,isterminal,direction]=jpke_policy_domain_events(~,y,scenario,p)
% Stop at FIRST economic-domain boundary, not at an arbitrary theta value.
% Primary deficit and Domar margin are equilibrium-level restrictions and
% are intentionally NOT imposed at every point of a transient trajectory.
k=y(1);theta=y(2);b=y(3);
if theta<=-0.999999
    % Never evaluate poles at theta=-1 in ODE event trial steps.
    theta=-0.999999;
end
z=jpke_model_point(theta,scenario,p);
if ~isfinite(z.u)
    value=-ones(12,1);
else
    e=z.u*k;
    value=[k;theta;z.u;1-z.u;e;1-e; ...
        z.tw;z.tm-z.tw;z.tc-z.tm;1-z.tc;z.D;b];
end
isterminal=ones(size(value));direction=-ones(size(value));
end
