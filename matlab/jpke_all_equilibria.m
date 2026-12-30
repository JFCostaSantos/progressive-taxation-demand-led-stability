function audit=jpke_all_equilibria(scenario,p)
% Enumerates ALL finite roots of the EXACT scalar stationarity polynomial.
% Unlike a sign-change grid, this captures tangencies and multiple roots.
% Does not impose any arbitrary finite upper bound on theta.
[coef,poly]=jpke_stationarity_polynomial(scenario,p);
audit=struct(); audit.scenario=scenario; audit.mu=p.mu_theta;
audit.polynomial=poly; audit.polynomialDesc=coef;
audit.rootsComplex=[];audit.realRoots=[];audit.positiveRoots=[];
audit.positiveRootsWithMultiplicity=[];
audit.candidates=struct('theta',{},'k',{},'b',{},'z',{},'flags',{}, ...
    'J2',{},'eigenvalues',{},'trace',{},'determinant',{}, ...
    'maxRealEigenvalue',{},'localStable',{},'residual',{});
audit.admissibleIndices=[];audit.nMathematicalRoots=0;
audit.nAdmissible=0;audit.uniqueAdmissible=false;
if numel(coef)<=1
    error('Stationarity numerator is constant or identically zero; inspect parameters.');
end
r=roots(coef);
audit.rootsComplex=r;audit.nMathematicalRoots=numel(r);
% Scale-aware imaginary-part tolerance; repeated complex roots near real line
% are reported in the diagnostic output instead of silently discarded.
realMask=abs(imag(r))<=1e-8.*max(1,abs(real(r)));
realRoots=sort(real(r(realMask)));
audit.realRoots=realRoots(:);
positiveRoots=realRoots(realRoots>0);
audit.positiveRootsWithMultiplicity=positiveRoots(:);
% Repeated algebraic roots represent ONE stationary state, not multiple
% different equilibria; preserve multiplicities separately above.
if ~isempty(positiveRoots)
    distinct=positiveRoots(1);
    for ir=2:numel(positiveRoots)
        if abs(positiveRoots(ir)-distinct(end)) > ...
                1e-8*max([1,abs(positiveRoots(ir)),abs(distinct(end))])
            distinct(end+1,1)=positiveRoots(ir); %#ok<AGROW>
        end
    end
    positiveRoots=distinct(:);
end
audit.positiveRoots=positiveRoots(:);
for j=1:numel(positiveRoots)
    theta=positiveRoots(j);
    z=jpke_model_point(theta,scenario,p);
    if z.validCore && isfinite(z.u) && z.u>0
        k=(p.beta_M*z.u-z.OmegaEff)/(p.lambda_delta*z.u);
        if strcmpi(scenario.closure,'deficit')
            b=z.primaryDeficit/z.domarMargin;
        else
            b=NaN;
        end
        [J,~]=jpke_jacobian_analytic2(k,theta,scenario,p);
        e2=eig(J);
        if strcmpi(scenario.closure,'deficit'), evals=[e2;z.lambdaDebt];
        else, evals=e2; end
        flags=jpke_admissibility(k,theta,b,z,scenario,p);
    else
        k=NaN;b=NaN;J=nan(2);evals=nan(2,1);
        flags=jpke_admissibility(k,theta,b,z,scenario,p);
    end
    ci=struct('theta',theta,'k',k,'b',b,'z',z,'flags',flags, ...
        'J2',J,'eigenvalues',evals,'trace',trace(J), ...
        'determinant',det(J),'maxRealEigenvalue',max(real(evals)), ...
        'localStable',all(real(evals)<0),'residual',abs(z.H));
    audit.candidates(end+1)=ci; %#ok<AGROW>
end
if ~isempty(audit.candidates)
    audit.admissibleIndices=find(arrayfun(@(v)v.flags.all,audit.candidates));
end
audit.nAdmissible=numel(audit.admissibleIndices);
% Count distinct admissible REAL roots, rather than multiplicity.
if audit.nAdmissible==1
    audit.uniqueAdmissible=true;
end
end
