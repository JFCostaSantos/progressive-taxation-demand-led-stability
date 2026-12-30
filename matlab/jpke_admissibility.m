function flags = jpke_admissibility(k,theta,b,z,scenario,p)
% Closure-specific admissibility. Debt conditions are not imposed on B0/B1.
flags = struct();
flags.stateFinite = isfinite(k) && isfinite(theta);
flags.kPositive = isfinite(k) && k>0;
flags.thetaPositive = isfinite(theta) && theta>0;
flags.utilization = isfinite(z.u) && z.u>0 && z.u<1;
flags.employment = isfinite(z.u*k) && z.u*k>0 && z.u*k<=1;
flags.epsilonPositive = isfinite(z.epsilon) && z.epsilon>0;
flags.taxRates = all(isfinite([z.tw,z.tm,z.tc])) && ...
    z.tw>0 && z.tw<z.tm && z.tm<z.tc && z.tc<1;
flags.keynesian = isfinite(z.D) && z.D>0;

switch lower(scenario.closure)
    case 'balanced'
        flags.fiscalComposition = isfinite(z.sigmaG) && z.sigmaG>=0 && z.sigmaG<=1 && ...
            z.iG>=0 && z.currentSpending>=0 && ...
            abs((z.iG+z.currentSpending)-z.revenue) <= 1e-8*(1+abs(z.revenue));
        flags.primaryDeficit = true;
        flags.domarMargin = true;
        flags.debtPositive = true;
        flags.debtStable = true;
    case 'deficit'
        flags.fiscalComposition = true;
        flags.primaryDeficit = isfinite(z.primaryDeficit) && z.primaryDeficit>0;
        flags.domarMargin = isfinite(z.domarMargin) && z.domarMargin>0;
        flags.debtPositive = isfinite(b) && b>0;
        flags.debtStable = isfinite(z.lambdaDebt) && z.lambdaDebt<0;
end

names = fieldnames(flags);
ok = true;
for i=1:numel(names), ok = ok && flags.(names{i}); end
flags.all = ok;
flags.reason = jpke_flag_reason(flags);
end

function txt = jpke_flag_reason(f)
order = {'stateFinite','kPositive','thetaPositive','utilization','employment', ...
    'epsilonPositive','taxRates','keynesian','fiscalComposition', ...
    'primaryDeficit','domarMargin','debtPositive','debtStable'};
bad={};
for i=1:numel(order)
    if isfield(f,order{i}) && ~f.(order{i}), bad{end+1}=order{i}; end %#ok<AGROW>
end
if isempty(bad), txt='admissible'; else, txt=strjoin(bad,', '); end
end
