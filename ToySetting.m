function prob = ToySetting_v2
    clear all; close all;

    % * Target system
    % - dimension
    prob.nu = 1;
    prob.nx = 2;
    prob.ny = 0;
    % - control model
    Ts = 0.3;
    prob.dt = Ts;
    prob.A  = [1 Ts; 0 1];
    prob.B  = [1/2*Ts^2; Ts];
    prob.C  = zeros(prob.ny,prob.nx);
    prob.x0 = [-1;0];        % Initial state
    % - label
    prob.xstr = {'$p$','$v$'};
    prob.ustr = {'$u$'};

    % * Static subspace: xr = Zx * theta, ur = Zu * theta
    [prob.Zx,prob.Zu] = static_subspace(prob.A, prob.B);

    % * Control problem
    prob.Te  = 10;           % Simulation duration [s] (for mode >= 0)
    prob.N   = 10;           % Horizon length 
    prob.NMB = 1;            % Move-blocking DoF (<= N) (for P2MB)
    % - Lower-level
    prob.Qx_L = eye(prob.nx);      % State cost
    prob.Qy_L = zeros(prob.ny);      % Output cost
    prob.R_L  = 0.1*eye(prob.nu);  % Input cost
    prob.P_L  = prob.Qx_L;          % Terminal cost
    prob.uub_L = ones(prob.nu,1);   % Input upper-bound
    prob.ulb_L = -ones(prob.nu,1);  % Input lower-bound
    % - Upper-level
    prob.Qx_U = prob.Qx_L;          % State cost
    prob.Qy_U = prob.Qy_L;          % Output cost
    prob.R_U  = prob.R_L;           % Onput cost
    prob.P_U  = prob.P_L;           % 
    prob.xub_U = [ 0; inf];   % Input upper-bound
    prob.xlb_U = [-inf;-inf];   % Input lower-bound
    % prob.Af_U = [1 0; -1 0];
    % prob.bf_U = 0.1*[1; 1];
    % - Target
    prob.ut  = [0];
    prob.xt  = [1;0];

    % * Stable reference
    % - Optimal static reference 
    %   used in terminal cost for (P1-3), in all state cost for HMPC (P0)
    [prob.xs, prob.us, prob.th, prob.nus] = optimal_static_ref(prob);
    prob.nus = 0*prob.nus; 

    % * Problem specific function
    prob.settingfile = mfilename;

end