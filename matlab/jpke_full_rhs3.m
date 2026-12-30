function dy=jpke_full_rhs3(t,y,scenario,p)
% Optional recursive debt state, no debt-to-real feedback.
rhs=jpke_rhs2(t,y(1:2),scenario,p);
z=jpke_model_point(y(2),scenario,p);
dbdt=z.primaryDeficit+z.lambdaDebt*y(3);
dy=[rhs;dbdt];
end
