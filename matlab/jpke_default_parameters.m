function p = jpke_default_parameters()
p = struct();
p.pi_bar = 0.30; p.t = 0.25; p.zeta_m = 0.50;
p.epsilon_ref = 0.02; p.theta_ref = 0.15; p.mu_theta = 0;
p.s_w = 0.05; p.s_m = 0.40; p.s_c = 0.80;
p.alpha_p = 0.04; p.alpha_G = 0.40; p.beta = 0.05; p.gamma = 0.15;
p.sigma_G0 = 0.20; p.sigma_G_eps = 1.00;
p.iG0 = 0.02; p.rho_epsilon = 0.50; p.gbar = 0.15;
p.r_b = 0.02; p.t_b = 0.20;
p.alpha_N = 0.10; p.beta_T = 0.08; p.chi_G = 0.05;
p.lambda_delta = 0.08; % raised from 0.02 to help satisfy e=u*k<=1
p.Omega0 = 0.51; p.phi = 0.50; p.beta_M = 0.80;
p.fdStep = 1e-5;
end
