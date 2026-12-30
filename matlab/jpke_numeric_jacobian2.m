function J=jpke_numeric_jacobian2(k,th,scenario,p)
y=[k;th]; h=p.fdStep; J=zeros(2);
for j=1:2
    step=h*max(1,abs(y(j))); yp=y; ym=y; yp(j)=yp(j)+step; ym(j)=ym(j)-step;
    fp=jpke_rhs2(0,yp,scenario,p); fm=jpke_rhs2(0,ym,scenario,p);
    J(:,j)=(fp-fm)/(2*step);
end
end
