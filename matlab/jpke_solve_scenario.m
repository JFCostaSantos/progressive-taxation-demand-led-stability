function result = jpke_solve_scenario(scenario,p,thetaRange,verboseRejected)
if nargin<4, verboseRejected=false; end
result = jpke_empty_result(scenario,p);

rootsTheta = jpke_roots_from_grid(@gap,thetaRange(1),thetaRange(2),1600);
result.nMathematicalRoots = numel(rootsTheta);

blankCandidate = jpke_empty_candidate();
candidates = repmat(blankCandidate,0,1);
rejected = repmat(blankCandidate,0,1);

for j=1:numel(rootsTheta)
    th=rootsTheta(j); z=jpke_model_point(th,scenario,p);
    if ~z.validCore || ~isfinite(z.u) || z.u<=0, continue; end
    k=(p.beta_M*z.u-z.OmegaEff)/(p.lambda_delta*z.u);
    if strcmpi(scenario.closure,'deficit')
        b=z.primaryDeficit/z.domarMargin;
    else
        b=NaN;
    end
    J2=jpke_numeric_jacobian2(k,th,scenario,p);
    ev2=eig(J2);
    if strcmpi(scenario.closure,'deficit'), ev=[ev2;z.lambdaDebt]; else, ev=ev2; end
    flags=jpke_admissibility(k,th,b,z,scenario,p);
    mech=jpke_mechanisms(th,scenario,p);

    c=blankCandidate;
    c.y=[k;th;b]; c.z=z; c.flags=flags; c.J2=J2; c.eig=ev;
    c.maxRealEig=max(real(ev)); c.mech=mech;
    if flags.all
        candidates(end+1,1)=c; %#ok<AGROW>
    else
        rejected(end+1,1)=c; %#ok<AGROW>
        if verboseRejected
            fprintf('    Rejected root: theta=%.6f, k=%.6f, u=%.6f, e=%.6f, eps=%.6f | %s\n', ...
                th,k,z.u,z.u*k,z.epsilon,flags.reason);
        end
    end
end

result.nRejected = numel(rejected);
result.rejected = rejected;
result.candidates = candidates;

if isempty(candidates)
    return;
end
[~,idx]=min([candidates.maxRealEig]);
best=candidates(idx);
result.found=true; result.y=best.y; result.z=best.z; result.flags=best.flags;
result.J2=best.J2; result.eig=best.eig; result.maxRealEig=best.maxRealEig;
result.mech=best.mech;

    function v=gap(th)
        zz=jpke_model_point(th,scenario,p);
        if zz.validCore, v=zz.H; else, v=NaN; end
    end
end

function c=jpke_empty_candidate()
c=struct('y',[NaN;NaN;NaN],'z',struct(),'flags',struct(),'J2',nan(2), ...
    'eig',NaN,'maxRealEig',NaN,'mech',struct());
end

function r=jpke_empty_result(s,p)
r=struct('name',s.name,'closure',s.closure,'mu',p.mu_theta,'found',false, ...
    'y',[NaN;NaN;NaN],'z',struct(),'flags',struct(),'J2',nan(2), ...
    'eig',NaN,'maxRealEig',NaN,'mech',struct(),'nMathematicalRoots',0, ...
    'nRejected',0,'rejected',repmat(jpke_empty_candidate(),0,1), ...
    'candidates',repmat(jpke_empty_candidate(),0,1), ...
    'revenueNeutral',jpke_empty_revenue_neutral());
end
