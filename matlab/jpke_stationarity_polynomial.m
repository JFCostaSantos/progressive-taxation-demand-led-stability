function [coeffDesc, info] = jpke_stationarity_polynomial(scenario,p)
% Exact polynomial numerator of the INTERIOR stationarity condition.
% Coefficients returned in MATLAB's descending-order convention for ROOTS.
% The derivation clears the (1+theta) denominator WITHOUT discretizing theta.
% In the balanced closure the condition is sbar-nu-chiG*sigmaG*tbar=0;
% division by strictly positive u discards only the non-interior u=0 root.
% In deficit finance H=[(beta-nu)*N*(1+theta)+M*Dnum]/Dnum.
% Real roots must still pass denominator and economic-admissibility checks.
if nargin<2, error('Call jpke_stationarity_polynomial(scenario,p).'); end
E = [p.epsilon_ref-p.mu_theta*p.theta_ref, p.mu_theta];
d = [1 1]; x = [0 1]; wage=1-p.pi_bar; pi0=p.pi_bar;
% theta-polynomial coefficient vectors are ASCENDING in this routine.
workerTax = local_add(1-p.t, E);             % (1-t+epsilon)
managerTax = local_add(1-p.t,-p.zeta_m*E);
capitalTax = local_add(1-p.t,-E);
sNum = local_add(local_add(p.s_w*wage*workerTax, ...
    p.s_m*wage*conv(managerTax,x)),p.s_c*pi0*conv(capitalTax,d));
A_num = local_add(local_add(pi0*d,p.zeta_m*wage*x),-wage);
tNum = local_add(p.t*d,conv(E,A_num));
profitTerm = p.gamma*pi0*capitalTax;
nu = p.alpha_N+p.beta_T;
mode='linked';
if isfield(scenario,'investment_mode') && ~isempty(scenario.investment_mode)
    mode=lower(char(scenario.investment_mode));
end
switch lower(scenario.closure)
    case 'deficit'
        switch mode
            case 'linked'
                I=local_add(p.iG0,p.rho_epsilon*E);
            case 'fixed_reference'
                I=p.iG0+p.rho_epsilon*p.epsilon_ref;
            otherwise
                error('Unsupported investment_mode: %s',mode);
        end
        N=local_add(local_add(p.alpha_p+p.gbar,(1+p.alpha_G)*I),profitTerm);
        Dnum=local_add(local_add(sNum,tNum),-p.beta*d);
        M=local_add(local_add(p.alpha_p,profitTerm),(p.alpha_G-p.chi_G)*I);
        G=local_add((p.beta-nu)*conv(N,d),conv(M,Dnum));
        info.identity='H(theta)=G(theta)/Dnum(theta)';
    case 'balanced'
        S=local_add(p.sigma_G0,p.sigma_G_eps*E);
        N=local_add(p.alpha_p,profitTerm);
        Dnum=local_add(local_add(sNum,-p.beta*d), ...
            -p.alpha_G*conv(S,tNum));
        G=local_add(local_add(sNum,-nu*d),-p.chi_G*conv(S,tNum));
        info.identity='H(theta)=N(theta)*G(theta)/Dnum(theta); u>0';
    otherwise
        error('Unknown closure: %s',scenario.closure);
end
G=local_trim(G);
coeffDesc=fliplr(G);
info.coeffAscending=G;
info.DnumeratorAscending=local_trim(Dnum);
info.NnumeratorAscending=local_trim(N);
info.investmentMode=mode;
info.degree=numel(G)-1;
info.exactPolynomial=true;
end

function c=local_add(a,b)
a=a(:)';b=b(:)';n=max(numel(a),numel(b));
c=zeros(1,n);c(1:numel(a))=a;c(1:numel(b))=c(1:numel(b))+b;
end
function c=local_trim(c)
c=c(:)';
while numel(c)>1 && abs(c(end))<=1e-14*max(1,max(abs(c)))
    c(end)=[];
end
end
