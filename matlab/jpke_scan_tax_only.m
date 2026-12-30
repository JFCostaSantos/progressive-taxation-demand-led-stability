function scan=jpke_scan_tax_only(p,muGrid)
% Grid scan of all admissible equilibria for a pure tax rule.
% Refinement is performed at observed transitions. Narrow disconnected
% stability intervals below grid resolution cannot be globally ruled out.
if nargin<2 || isempty(muGrid), muGrid=linspace(0,1,501); end
muGrid=unique(sort(muGrid(:)'));
sc=struct('name','D_pure','closure','deficit','mu',NaN, ...
    'investment_mode','fixed_reference');
n=numel(muGrid);
na=zeros(n,1);nStable=zeros(n,1);
tr=nan(n,1);dt=nan(n,1);maxEig=nan(n,1);
theta=nan(n,1);epsilon=nan(n,1);u=nan(n,1);k=nan(n,1);
b=nan(n,1);e=nan(n,1);
for j=1:n
    pp=p;pp.mu_theta=muGrid(j);sc.mu=pp.mu_theta;
    a=jpke_all_equilibria(sc,pp);
    na(j)=a.nAdmissible;
    if a.nAdmissible>0
        c=a.candidates(a.admissibleIndices);
        nStable(j)=sum([c.localStable]);
        % Representative chosen by most stable real eigenvalue, but counts
        % retain every admissible branch at that parameter value.
        [~,idx]=min([c.maxRealEigenvalue]);cc=c(idx);
        tr(j)=cc.trace;dt(j)=cc.determinant;
        maxEig(j)=cc.maxRealEigenvalue;
        theta(j)=cc.theta;epsilon(j)=cc.z.epsilon;
        u(j)=cc.z.u;k(j)=cc.k;b(j)=cc.b;e(j)=cc.z.u*cc.k;
    end
end
stable=nStable>0;
changes=find(diff(stable)~=0);
boundaries=nan(numel(changes),1);
for j=1:numel(changes)
    l=muGrid(changes(j));r=muGrid(changes(j)+1);
    stateL=stable(changes(j));
    % Boolean bisection retains transitions caused by either eigenvalue
    % crossing or admissibility boundaries; no assumption of monotonicity.
    for it=1:45
        m=(l+r)/2;
        pp=p;pp.mu_theta=m;sc.mu=m;
        a=jpke_all_equilibria(sc,pp);
        isStable=any(arrayfun(@(v)v.localStable,a.candidates(a.admissibleIndices)));
        if isStable==stateL, l=m;else,r=m;end
        if r-l<1e-10,break;end
    end
    boundaries(j)=(l+r)/2;
end
intervals=zeros(0,2);
if any(stable)
    starts=find(diff([false;stable])==1);
    ends=find(diff([stable;false])==-1);
    for j=1:numel(starts)
        lo=muGrid(starts(j));hi=muGrid(ends(j));
        if starts(j)>1
            ix=find(changes==starts(j)-1,1);
            if ~isempty(ix),lo=boundaries(ix);end
        end
        if ends(j)<n
            ix=find(changes==ends(j),1);
            if ~isempty(ix),hi=boundaries(ix);end
        end
        intervals(end+1,:)=[lo hi]; %#ok<AGROW>
    end
end
scan=struct('mu',muGrid(:),'nAdmissible',na,'nStable',nStable, ...
    'stable',stable,'trace',tr,'determinant',dt,'maxRealEigenvalue',maxEig, ...
    'theta',theta,'epsilon',epsilon,'u',u,'k',k,'b',b,'employment',e, ...
    'boundaries',boundaries,'stableIntervals',intervals, ...
    'gridStepMax',max(diff(muGrid)),'notes', ...
    'Intervals are conditional on the scanned mu-range; unresolved narrow components may require adaptive scanning.');
end
