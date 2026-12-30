function rootsOut=jpke_roots_from_grid(fun,a,b,n)
x=linspace(a,b,n); y=nan(size(x));
for i=1:n, try, y(i)=fun(x(i)); catch, y(i)=NaN; end, end
r=[];
for i=1:n-1
    if isfinite(y(i)) && abs(y(i))<1e-9, r(end+1)=x(i); end %#ok<AGROW>
    if isfinite(y(i)) && isfinite(y(i+1)) && y(i)*y(i+1)<0
        try, r(end+1)=fzero(fun,[x(i),x(i+1)]); catch, end %#ok<AGROW>
    end
end
if isempty(r), rootsOut=[]; else, rootsOut=unique(round(r*1e10)/1e10); end
end
