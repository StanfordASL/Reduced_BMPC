function [xs,us,ths,nus,mus] = optimal_static_ref(prob)
    A   = prob.A;
    B   = prob.B;
    xt  = prob.xt;
    ut  = prob.ut;
    xub = prob.xub_U;
    xlb = prob.xlb_U;
    uub = prob.uub_L;
    ulb = prob.ulb_L;

    idx = isnan(xub);
    xub(idx) = inf;

    % z = [x;u], N = [Nx;Nu], zr = N*r
    nx  = prob.nx;
    nu  = prob.nu;
    Ix  = eye(nx);
    Iu  = eye(nu);
    Iz  = eye(nx+nu);
    zt  = [xt;ut];
    Q   = prob.Qx_U;
    R   = prob.R_U;
    Zx  = prob.Zx;
    Zu  = prob.Zu;
    
    % Stability: Aeq * z := [Ix-A,-B] * z = 0 =: beq
    Aeq = [Ix-A, -B]; % = S
    beq = zeros(nx,1);

    % Constraint 
    % a) w/o prestabilizing
    %    Aineq * z := [Iz;-Iz] * z <= [zub; -zlb] =: bineq
    Aineq0 = [Iz; -Iz];
    zlb = [xlb;ulb];
    zub = [xub;uub];
    bineq0 = [zub; -zlb];
    nact = ~isinf(bineq0);
    Aineq = Aineq0(nact,:);
    bineq = bineq0(nact);

    % b) w/ prestabilizing
    %    Aineq * z := [Iz;-Iz]*M*z = [Iz;-Iz]*[x;v] <= [zub; -zlb] =: bineq
    if isfield(prob,'K')
        % [x;v] = [Ix, O; -K, Iu] * z = M * z
        K   = prob.K_U;
        M  = [Ix, zeros(nx,nu); -K, Iu];
        AM = Aineq0 * M;
        Aineq = AM(nact,:);
    end

    % Obj: f(z) = 1/2*(z-zt)'*P*(z-zt) = 1/2*z'*P*z + (-P*zt)'*z + c.
    P = blkdiag(Q,R);
    q = -P*zt;
    % [zs,~,info,~,ds] = quadprog(P,q,[],[],Aeq,beq,zlb,zub,[],...
    [zs,~,info,~,ds] = quadprog(P,q,Aineq,bineq,Aeq,beq,[],[],[],...
        optimoptions('quadprog','Display','none','MaxIterations',10000));
    assert(info==1||info==2,'Failed to find optimal stable point');
    nus = ds.eqlin;
    mus = ds.ineqlin;
    ths = [Zx;Zu]\zs; % zs = [Nx;Nu] * theta
    xs  = zs(1:nx);
    us  = zs(nx+(1:nu));
    Lgrad = P*(zs-zt) + Aeq'*nus + Aineq'*mus;

    fprintf('[Optimal stable reference]\n');
    fprintf('* norm([I-A,-B]*zs) = %e\n', norm(Aeq*zs) );
    fprintf('* norm( xs - Zx*th) = %e\n', norm(xs-Zx*ths) );
    fprintf('* norm( us - Zu*th) = %e\n', norm(us-Zu*ths) );
    fprintf('* norm( dL/dz )     = %e\n', norm(Lgrad) );
end