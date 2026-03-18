function out = bilvlMPC(varargin)
    clear MPCplot
    %% ======================= SYSTEM SETTINGS ============================

    % * Mode
    % -1: Single OCP comparison under x = x0
    %  0: P0 closed-loop sim
    %  1: P1 closed-loop sim
    %  2: P2 closed-loop sim
    %  3: P3 closed-loop sim
    % 10: P1(M) closed-loop sim
    % 20: P2(M) closed-loop sim
    % 99: Initial state responce 
    if nargin >= 1
        mode = varargin{1};
    else
        mode = -1; % manual
    end    

    % * Problem file
    prob = ToySetting;
    % prob = Quadrotor_setting;

    %% ===================== PROBLEM DEFINITION ===========================
    
    % * Targget system
    % - Dimension
    nu = prob.nu;
    nx = prob.nx;
    ny = prob.ny;
    % - Control model
    dt = prob.dt;
    A  = prob.A;
    B  = prob.B;
    C  = prob.C;
    Zx = prob.Zx;       % State reference map
    Zu = prob.Zu;       % Input reference map
    x0 = prob.x0;       % Initial state
    if isfield(prob,'xstr')
        xstr = prob.xstr;
        ustr = prob.ustr;
    else
        xstr = {};
        ustr = {};
    end
    % * Control problem
    % - Horizon
    Te  = prob.Te;      % Simulation duration [s] (for mode >= 0)
    N   = prob.N;       % Horizon length 
    NMB = prob.NMB;     % Move-blocking DoF (<= N) (for P2MB)
    NU  = N*nu;         % Total input in horizon
    NX  = N*nx;         % Total state in horizon
    Ns  = floor(Te/dt); % Total simulation steps
    T   = dt*(1:N);     % Time in a single horizon
    iN  = ones(N,1);    % N-dim binary vector
    IN  = eye(N);       % N x N unit matrix
    INm = eye(NU);      % NU x NU unit matrix
    % - Lower-level
    Qx_L  = prob.Qx_L;      % State cost
    Qy_L  = prob.Qy_L;      % Output cost
    Q_L   = Qx_L+C'*Qy_L*C; % Combined cost
    R_L   = prob.R_L;       % Input cost
    P_L   = prob.P_L;       % Terminal cost
    uub_L = prob.uub_L;     % Input upper-bound
    ulb_L = prob.ulb_L;     % Input lower-bound
    % - Upper-level
    Qx_U  = prob.Qx_U;      % State cost
    Qy_U  = prob.Qy_U;      % Output cost
    Q_U   = Qx_U+C'*Qy_U*C; % Combined cost
    R_U   = prob.R_U;       % Input cost    
    P_U   = prob.P_U;       % Terminal cost    
    xub_U = prob.xub_U;     % State upper-bound
    xlb_U = prob.xlb_U;     % State lower-bound
    if isfield(prob,'Af_U') % State terminal constraint
        Af_U  = prob.Af_U;
        bf_U  = prob.bf_U;
    else
        Af_U  = [];
        bf_U  = [];
    end
    xt    = prob.xt;        % State target for stage cost
    ut    = prob.ut;        % Input target for stage cost
    th    = prob.th;        % Optimal stable reference
    xs    = Zx*th;          % Primal for terminal cost (state)
    us    = Zu*th;          % Primal for terminal cost (input)
    nus   = prob.nus;       % Dual for terminal cost
    % - Stacking
    [Abar,Bbar] = stacking(A,B,N);
    Qbar_L = blkdiag(kron(eye(N-1),Q_L),P_L);
    Rbar_L = kron(IN,R_L);
    Zxbar  = kron(IN,Zx);
    Zubar  = kron(IN,Zu);
    Qbar_U = blkdiag(kron(eye(N-1),Q_U),P_U);
    Rbar_U = kron(eye(N),R_U);
    TH0    = kron(iN,th);
    Xt     = kron(iN,xt);
    Ut     = kron(iN,ut);
    Xt((end-nx+1):end) = xs;
    Lift1  = [eye(nx);zeros(nx*(N-1),nx)];
    ExtN   = [zeros(nx,(N-1)*nx), eye(nx)];

    % * External input: Signal drop ratio / Move-blocking
    rdrop = [0;0]; % [upper; lower]
    if nargin >= 2
        if mode == -1
            NMB = varargin{2};
        else
            rdrop = varargin{2};
        end
    end

    % * Move-blocking matrix
    function [M,W] = Mi_blk(NMB)
        Midx = [1:NMB,NMB*ones(1,N-NMB)];
        Nr   = numel(unique(Midx));
        M    = zeros(N,Nr);
        for i = 1:N
            M(i,Midx(i)) = 1;
        end
        M  = kron(M,eye(nu));
        W  = null(M')';
    end
    M  = Mi_blk(NMB);
    Mp = Mi_blk(NMB+1);

    % * Prestabilization
    if isfield(prob,'K') % Enable
        % u = -K*x + v
        % U = -Kbar*X0 + V = -Kbar*(ZOH*X+Lift1*x) + V
        %   = -Kbar*(ZOH*Abar+Lift1)*x + ( I - Kbar*ZOH*Bbar )*V
        Kbar = kron(IN, prob.K);
        zoh  = zeros(N);
        zoh(2:end,1:end-1) = eye(N-1);
        ZOH  = kron(zoh,eye(nx)); % [N*nx,N*nx]
    else % Disable
        % Kxbar = O, Kvbar = I => U = V
        % Kxbar = zeros(NU,NX);
        % Kvbar = eye(NU);
        Kbar = zeros(NU,NX);
        ZOH  = zeros(NX);
    end

    % * Inequality constraint building routine: A * U <= b
    function [A,b,n] = build_inequality(uub,ulb,xub,xlb)

        % * Input constraints: AU * U <= bu
        %   (prestab) AU*(I-Kbar*ZOH*Bbar)*V <= bu + AU*Kbar*(ZOH*Abar+Lift1)*x
        [AUub, bUub] = vec2Ab(uub,nu,N, 1);
        [AUlb, bUlb] = vec2Ab(ulb,nu,N,-1);
        AU = [AUub; AUlb] * (eye(NU)-Kbar*ZOH*Bbar);
        bU = @(x) [bUub; bUlb] + [AUub; AUlb]*Kbar*(ZOH*Abar+Lift1)*x;
    
        % * State constraints: Ax0 * X <= bx0
        %   => Ax0*(Abar*x+Bbar*U) <= bx0  (U is V if prestab)
        %   => Ax0*Bbar*U <= bx0 - Ax0*Abar*x  <=: Ax * U <= bx
        [AXub, bXub] = vec2Ab(xub,nx,N, 1);
        [AXlb, bXlb] = vec2Ab(xlb,nx,N,-1);
        AX  = [AXub; AXlb] * Bbar;
        bX  = @(x) [bXub; bXlb] - [AXub; AXlb]*Abar*x;
    
        % * Combine
        A = [AU; AX];
        b = @(x) [bU(x); bX(x)];
        n = size(A,1);
    end

    % * Lower-level objective: fl(U,R,x)
    %   = 1/2 (X-Xr)'*Qbar*(X-Xr) + 1/2 (U-Ur)'*Rbar*(U-Ur)
    %   = 1/2 (Abar*x+Bbar*U-Nxbar*R)'*Qbar*(Abar*x+Bbar*U-Nxbar*R) + 1/2 (U-Nubar*R)'*Rbar*(U-Nubar*R)
    %   = 1/2 U'*(Bbar'*Qbar*Bbar+Rbar)*U 
    %       + (Bbar'*Qbar*Abar*x-(Bbar'*Qbar*Nxbar+Rbar*Nubar)*R)'*U + const.
    %   = 1/2 U'* Hl * U + pl(R,x)' * U + const.
    function v = fl(U,R,x)
        X  = Abar*x + Bbar*U;
        Xr = Zxbar*R;
        Ur = Zubar*R;
        v  = 1/2*(X-Xr)'*Qbar_L*(X-Xr) + 1/2*(U-Ur)'*Rbar_L*(U-Ur);
    end
    Cx  = Bbar'*Qbar_L*Abar;
    GMbar= - (Bbar'*Qbar_L*Zxbar + Rbar_L*Zubar);
    pl  = @(TH,x) Cx*x + GMbar*TH;
    Hl  = Bbar'*Qbar_L*Bbar + Rbar_L;

    % * Lower-level constraint: gl(U,x) = Al*U - bl(x) <= 0
    [Al,bl,ngl] = build_inequality(uub_L,ulb_L,[],[]);
    gl = @(U,x) Al*U - bl(x);

    % * Upper-level objective: fu(U,x)
    %   = 1/2 (X-Xt)'*Qbar*(X-Xt) + 1/2 (U-Ut)'*Rbar*(U-Ut) - nus'*(xN-xs)
    %   = 1/2 (Abar*x+Bbar*U-Xt)'*Qbar*(Abar*x+Bbar*U-Xt) + 1/2 (U-Ut)'*Rbar*(U-Ut) - nus'*ExtN*(X-Xt)
    %   = 1/2 U'*(Bbar'*Qbar*Bbar+Rbar)*U 
    %       + (Bbar'*Qbar*Abar*x-(Bbar'*Qbar*Xt+Rbar*Ut)-Bbar'*ExtN'*nus)'*U + const.
    %   = 1/2 U'* Hu * U + pu(x)' * U + const.
    function v = fu(U,x)
        X  = Abar*x + Bbar*U;
        v  = 1/2*(X-Xt)'*Qbar_U*(X-Xt) + 1/2*(U-Ut)'*Rbar_U*(U-Ut) - nus'*ExtN*(X-Xt);
    end
    pu = @(x) Bbar'*Qbar_U*Abar*x - (Bbar'*Qbar_U*Xt + Rbar_U*Ut) - Bbar'*ExtN'*nus;
    Hu = Bbar'*Qbar_U*Bbar + Rbar_U;

    % * Upper-level constraint: gu(U,x) = Au*U - bu(x) <= 0
    [Au,bu,ngu] = build_inequality([],[],xub_U,xlb_U); % bu(x)
    gu = @(U,x) Au*U - bu(x);
    % - terminal
    %   Af_U * xN = Af_U*ExtN*X = Af_U*ExtN*(Abar*x0+Bbar*U) <= bf_U
    %   Af_U*ExtN*Bbar*U <= bf_U - Af_U*ExtN*Abar*x0
    if ~isempty(Af_U)
        Au = [Au; Af_U*ExtN*Bbar];
        bu = @(x) [bu(x); bf_U - Af_U*ExtN*Abar*x];
    end

    % ================== (P0) Single level linear MPC =====================
    % P0(Ur): min_U fl(U;TH,x) s.t. gl(U;x) <= 0  (<=> U in S0(TH,x))

    % * Control law: u_P0 = K0(TH,x)
    function [u,U,f] = K0(x,TH,str)
        % U0 = (eye(NU)-Kbar*ZOH*Bbar)\Kbar*(ZOH*Abar+Lift1)*x; % <=> V=0
        U  = QP(Hl,pl(TH,x),Al,bl(x),qpopts('none'));
        X  = Abar*x + Bbar*U;
        Xr = Zxbar*TH;
        Ur = Zubar*TH;
        u  = U(1:nu);

        f  = fu(U,x);
        if nargin == 3
            MPCplot(str,prob,T,U,X,TH,x,ustr,xstr);
        end
    end
    
    % ==================  (P1) Bilevel MPC (fu=fl) ========================
    % P1 : min_{U,TH} fu(U,x) s.t. U = U*(TH,x), where fu(U,x) = fl(U;0,x)
    % P1': min_{TH} fu(U*(x,TH),x) =: fu'(TH,x)

    % * Hyper objective fu' & gradient dfu'/dTH
    function [v,dv,U,X] = fu_hyper(M,PH,x)
        % Lower-level solution
        [U,~,~,~,MU1] = QP(Hl,pl(M*PH,x),Al,bl(x),qpopts('none'));
        X  = Abar*x + Bbar*U;
        Mu = MU1.ineqlin;
    
        % Sensitivity (w/ strict complementality assumption)
        % Fl := [ Hl*U + pl(TH,x) + Al'*Mu ; diag(Mu)*(Al*U - bl) ]
        % Zl := [ U; Mu]
        pFlpZ  = [ Hl, Al'; diag(Mu)*Al, diag(Al*U-bl(x))];
        pFlpTH = [ GMbar; 0*Al];
        dZldTH = -pFlpZ\pFlpTH;
        dUdTH  = dZldTH(1:NU,:);
        dfudU  = (Hu*U + pu(x))';
        dfudTH = dfudU*dUdTH;
        dfudPH = dfudTH*M;

        % Result
        dv = dfudPH;
        v  = fu(U,x);
    end
    function [v,veq,dv,dveq] = gu_hyper(M,PH,x)
        % Lower-level solution
        [U,~,~,~,MU1] = QP(Hl,pl(M*PH,x),Al,bl(x),qpopts('none'));
        X  = Abar*x + Bbar*U;
        Mu = MU1.ineqlin;
    
        % Sensitivity (w/ strict complementality assumption)
        % Fl := [ Hl*U + pl(TH,x) + Al'*Mu ; diag(Mu)*(Al*U - bl) ]
        % Zl := [ U; Mu]
        pFlpZ  = [ Hl, Al'; diag(Mu)*Al, diag(Al*U-bl(x))];
        pFlpTH = [ GMbar; 0*Al];
        dZldTH = -pFlpZ\pFlpTH;
        dUdTH  = dZldTH(1:NU,:);
        pgupU  = Au;
        pgupTH = pgupU*dUdTH;
        pgupPH = pgupTH*M;

        % Result
        dv = pgupPH';
        v  = (Au*U - bu(x));
        dveq = [];
        veq  = [];
    end

    % * Control law: TH1 = K1M(x)
    function [TH,U,f,PH] = K1(M,x,PHi,str)
        % dsp = 'iter-detailed';
        dsp = 'none';
        if isempty(M); M = INm; end
        PH = fmincon(@(PH) fu_hyper(M,PH,x),PHi,[],[],[],[],[],[],@(PH) gu_hyper(M,PH,x),...
              optimoptions('fmincon','Display',dsp,'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true));
        TH = M*PH;
        Xr = Zxbar*TH;
        Ur = Zubar*TH;
        [f,~,U,X] = fu_hyper(M,PH,x);
        if nargin == 4
            MPCplot(str,prob,T,U,X,TH,x,ustr,xstr);
        end
    end
    
    % =========== (P2) Reduction of bilevel MPC ===========================
    % P2 : min_{U,TH} fu(U;x) s.t. dfl/dU(U;TH,x) = 0, gl(U;x) <= 0
    % dfl/dU = 0 <=> Hl*U + pl(TH,x) = Hl*U + Cx*x + CR*TH = 0
    %            <=> U = E*TH + F*x, E = -Hl\CR, F = -Hl\Cx
    % P2': min_{TH} fur(TH;x) := fu(E*TH+F*x;x) s.t. glr(TH;x) := gl(E*TH+F*x;x) <= 0
    
    % * Parameter for P2 : fu(U;x) = 1/2*U'*Hu*U + pu(x)'*U + const.
    Alu = [Al;Au];
    blu = @(x) [bl(x);bu(x)];
    dfu = @(U,x) Hu*U + pu(x);
    
    % * Parameter for P2' : 
    %   fur(TH;x) := fu( E*TH + F*x ; x)
    %   = 1/2*(E*TH+F*x)'*Hu*(E*TH+F*x) + pu(x)'*(E*TH+F*x) + const.
    %   = 1/2*TH'*E'*Hu*E*TH + (E'*(Hu*F*x+pu(x)))'*TH + const.
    %   = 1/2 TH'*Hur*TH + pur(x)'*TH + const.
    E   = -Hl\GMbar;
    F   = -Hl\Cx;
    Hur = E'*Hu*E;
    pur = @(x) E'*(Hu*F*x + pu(x));
    Aur = Alu*E;
    bur = @(x) blu(x) - Alu*F*x;
    % Ust = @(TH,x) E*TH + F*x;
    THst= @(U,x)  -pinv(GMbar)*(Hl*U+Cx*x); % for ill-conditioned GMbar
    dfur= @(TH,x) Hur*TH + pur(x);

    % * Parameter for P2M: fuv(V; x) = fur( M*V; x)
    %   = 1/2 V'*M'*Hur*M*V + (M'*pur(x))'*V + const.
    %   = 1/2 V'*Huv*V + puv(x)*V + const.
    HuM = @(M)   M'*Hur*M;
    puM = @(M,x) M'*pur(x);
    AuM = @(M)   Aur*M;    
    buM = @(x)   bur(x);
    dfuM= @(M,PH,x) HuM(M)*PH + puM(M,x);

    % * Control law: TH = K2M(x)
    % P2M : min_{V}  fur(M*V;x) s.t. glr(M*V;x) <= 0,
    %        where M is column full-rank matrix
    function [TH,U,f,PH] = K2(M,x,str)
        if isempty(M); M = INm; end
        PH = QP(HuM(M),puM(M,x),AuM(M),buM(x),qpopts('none'));
        TH = M*PH;
        Xr = Zxbar*TH;
        Ur = Zubar*TH;
        U  = E*TH + F*x;
        X  = Abar*x + Bbar*U;
        f  = fu(U,x);
        if nargin == 3
            MPCplot(str,prob,T,U,X,TH,x,ustr,xstr);
        end
    end

    % =========== (P3) Centralized MPC ====================================
    % P3 : min_{U} fu(U;x) s.t. gu(U;x)<=0, gl(U;x) <= 0
    function [U,f] = K3(x,str)
        U  = QP(Hu,pu(x),Alu,blu(x),qpopts('none'));
        X  = Abar*x + Bbar*U;
        f  = fu(U,x);
        if nargin == 2
            MPCplot(str,prob,T,U,X,[],x,ustr,xstr);
        end
    end

    % =========== Diagnosis ===============================================
    fprintf('[Problem diagnosis]\n');
    Hdiag('GM_Q ',-(B'*Q_L*Zx+R_L*Zu));
    Hdiag('GM_P ',-(B'*P_L*Zx+R_L*Zu));
    Hdiag('GMbar',GMbar);
    Hdiag('Hl ', Hl);
    Hdiag('Hu ', Hu);
    Hdiag('Hu''',Hur);

    % =========== Performance degradation bound ===========================
   function [d,dim] = Delta(w,x0,Mhat,eps,str)
        [AuMp_tgt,I_tgt,g_tgt] = target_set(w, AuM(Mhat), buM(x0), eps);
        HuMp_inv = pinv(HuM(Mhat)); % for ill-conditioned Hessian
        dfuM_w = dfuM(Mhat,w,x0);
        Hmu = AuMp_tgt*HuMp_inv*AuMp_tgt';
        pmu = AuMp_tgt*HuMp_inv*dfuM_w - g_tgt;
        cmu = dfuM_w'*HuMp_inv*dfuM_w;
        d = cmu/2; dim = numel(I_tgt);
        if isempty(Hmu)
            fmu = 0;
        else
            [~,fmu] = quadprog(sym(Hmu),pmu,[],[],[],[],0*pmu,[],[],qpopts('none'));
        end
        d = d + fmu;
        fprintf(' <= %f (%s NNQP [%d-dim])\n', d, str, dim);
    end

    %% ==================== MAIN FUNCTIONS ================================
    out = struct('prob',prob,'mode',mode,'filename',mfilename); rng(1);
    if mode == -1 % -- Single OCP comparison & bound evaluation ----------- 

        % * Solve problems
        rng(1);
        THi = (rand(NU,1) - 0.5)*20;
        PHi = (rand(NMB*nu,1)-0.5)*20;

        [~,out.V3]       = K3(x0,         'P3: Centralized MPC'); % must call this 1st
        [~,U0,out.V0]    = K0(x0,TH0,     'P0: Hierarchical MPC');
        [~,~,out.V1]     = K1([],x0,0*THi,'P1: Bilevel MPC (Zero init)');
        [~,~,out.V1M]    = K1(M,x0,PHi,   'P1M: Move-blocked bilevel MPC');
        [~,~,out.V2]     = K2([],x0,      'P2: Reduced bilevel MPC');
        [TH2M,~,out.V2M] = K2(M ,x0,      'P2M: Reduced and move-blocked bilevel MPC');
        [~,~,out.V1r]    = K1([],x0,THi,  'P1: Bilevel MPC (Random init)');
        [~,~,out.V2Mp]   = K2(Mp,x0);

        % * Least rank move-blocking
        THst0 = THst(U0,x0);
        if ~isfield(prob,'Mst')
            Ns = 50; rng(1); tol = 1e-5; %1e-5
            fprintf('[Least move-blocking construction] (%d samples)\n', Ns);
            fprintf('* Independency tolerance: %e\n* Data sampling: |', tol);
            if isfield(prob,'sample')
                DX = prob.sample(nx,Ns);
            else
                DX = 0.1*randn(nx,Ns);
            end
            X0 = x0 + DX;
            THdata = zeros(NU,Ns+1);
            for j = 1:Ns
                if mod(j,10); fprintf('*');
                else; fprintf('|');  end
                [~,U0] = K0(X0(:,j),TH0);
                THdata(:,j) = THst(U0,X0(:,j));
            end
            THdata(:,end) = THst0;
            Mst  = orth(THdata,tol); out.Mst = Mst;
            PH0 = Mst\THst0;
            fprintf('\n* Reconstruction error:\n  norm( (I-Mst*pinv(Mst))*TH0 ) = %e\n', norm(THst0-Mst*PH0));
        else
            Mst = prob.Mst;
        end
        [TH2Mst,~,out.V2Mst] = K2(Mst,x0, 'P2Mst: Reduced and minimal move-blocked bilevel MPC');

        % * Results
        fprintf('[Block matrix rank]\n');
        fprintf('* User setting: rank(M)   = %d (%d block)\n', rank(M),  NMB);
        fprintf('* Plus 1-block: rank(M+)  = %d (%d block)\n', rank(Mp), NMB+1);
        fprintf('* P0 dominant:  rank(Mst) = %d\n', rank(Mst));
        fprintf('* Full DoF:     rank(INm) = %d\n', rank(INm));

        fprintf('[Performance comparison]\n');
        fprintf('* V0     = %f\n', out.V0);
        fprintf('* V1     = %f\n', out.V1); 
        fprintf('* V1r    = %f\n', out.V1r); 
        fprintf('* V1(M)  = %f\n', out.V1M); 
        fprintf('* V2     = %f\n', out.V2);
        fprintf('* V2(Mst)= %f\n', out.V2Mst);
        fprintf('* V2(M+) = %f\n', out.V2Mp);
        fprintf('* V2(M)  = %f\n', out.V2M);
        fprintf('* V3     = %f\n', out.V3); 

        fprintf('[Degradation bounds]\n');
        % nex = 10; % min # of constraint to construct outer approx.
        eps = 5e-1; % near-active tolerance
        % eps = -NMB; % near-active tolerance
        fprintf('* V2(M) - V2(M+)\n  = %f (Actual solution [%d-dim])\n', out.V2M - out.V2Mp, (NMB+1)*nu);
        w = Mp\TH2M; % = Mp\TH2MMp\M*PH2M
        out.d2p_ex = Delta(w,x0,Mp,eps,'Ex-Tcone');
        out.d2p    = Delta(w,x0,Mp,1e-6,'Tcone');
        fprintf('* V2(M) - V2\n  = %f (Actual solution [%d-dim])\n', out.V2M - out.V2, NU);
        w = TH2M; 
        out.d2_ex = Delta(w,x0,INm,eps,'Ex-Tcone');
        out.d2    = Delta(w,x0,INm,1e-6,'Tcone');
        fprintf('* V2(Mst) - V2\n  = %f (Actual solution [%d-dim])\n', out.V2Mst - out.V2, NU);
        w = TH2Mst; 
        out.d2l_ex = Delta(w,x0,INm,eps,'Ex-Tcone');
        out.d2l    = Delta(w,x0,INm,1e-6,'Tcone');
        fprintf('* V0 - V2\n  = %f (Actual solution [%d-dim])\n', out.V0 - out.V2, NU);
        w = THst0;
        out.d0_ex = Delta(w,x0,INm,eps,'Ex-Tcone');
        out.d0    = Delta(w,x0,INm,1e-6,'Tcone');
        out.eps   = eps;

    else % -- MPC closed-loop simulation ---------------------------------- 
        
        x  = x0;
        y  = C*x;
        out.T  = dt*(0:Ns);
        out.X  = [x,NaN(nx,Ns)];
        out.Y  = [y,NaN(ny,Ns)];
        out.U  = NaN(nu,Ns+1);
        out.Xr = NaN(nx,Ns+1);
        out.Yr = NaN(ny,Ns+1);
        out.Ur = NaN(nu,Ns+1);
        out.TH = NaN(nu,Ns+1);
        out.FU = NaN(1,Ns+1);
        out.FL = NaN(1,Ns+1);
        out.GU = NaN(ngu,Ns+1);
        out.GL = NaN(ngl,Ns+1);
        out.CLF= NaN(3,Ns+1);
        DLG   = waitbar(0,'Computing...');
        tic;

        % * MPC main loop
        for k = 1:Ns

            xdrop = rand(1);
                
            % * Upper-level control law
            if xdrop >= rdrop(1) || k == 1
            switch mode
                case {0,3,99}
                    TH = kron(iN,prob.th);
                case 1
                    [TH,~] = K1([],x,zeros(NU,1));
                case 10
                    [TH,~] = K1(M,x,zeros(NMB*nu,1));
                case 2
                    [TH,~] = K2([],x);
                case 20
                    [TH,~] = K2(M,x);
                otherwise
                    error('Invalid case');
            end
            end
            Xr = Zxbar*TH;
            Ur = Zubar*TH;

            % * Lower-level control law
            if xdrop >= rdrop(2) || k == 1
                if mode == 3
                    U = K3(x);
                else
                    [~,U] = K0(x,TH);
                end
            end
            u = U(1:nu);

            if mode == 99; u = 0*u; end % Initial state responce

            % * Update and logging
            fl_k  = fl(U,TH,x); gl_k  = gl(U,x);
            fu_k  = fu(U,x);    gu_k  = gu(U,x);
            if isfield(prob,'update')
                [u,x,y] = prob.update(u,x,prob);
            else
                x = A*x + B*u;
                y = C*x;                
            end
            out.FL(:,k)   = fl_k;
            out.FU(:,k)   = fu_k;
            out.GL(:,k)   = gl_k;
            out.GU(:,k)   = gu_k;
            out.U(:,k)    = u;
            out.Ur(:,k)   = Ur(1:nu);
            out.X(:,k+1)  = x;
            out.Xr(:,k+1) = Xr(1:nx);
            out.Y(:,k+1)  = y;
            out.Yr(:,k+1) = C*Xr(1:nx);
            out.TH(:,k+1) = TH(1:nu);
            waitbar(k/Ns,DLG,['Step:',num2str(k),'/',num2str(Ns)]);

            % * Escape when diverge
            if fl_k > 1e15; break; end
        end
        out.time_total = toc;
        out.time_step  = out.time_total/k;
        close(DLG);
        
        % * Plot
        MPCplot('MPC Simulation',prob,out.T,out.U,out.X,out.TH,x0,ustr,xstr);
        if isfield(out.prob,'plot'); out = out.prob.plot(out); end
    end

    %% ==================== OUTPUT ========================================
    assignin('base','out',out);

end

%% Plot
function MPCplot(title,prob,T,U,X,TH,x,ustr,xstr)
    persistent ifig Ub Xb
    
    Nmax = 1000; % maximum plot points
    nu  = prob.nu;
    nx  = prob.nx;

    reset = false;
    if isempty(TH)
        TH = nan*U;
        reset = true;
        ifig = 0;
    end
    if isempty(ifig); ifig = 0; end
    ifig = ifig + 1;

    % * For mode == -1
    if T(1) ~= 0
        T = [0,T];
        U = [U;nan(nu,1)];  % [u_0,u_1,...,u_N]
        X = [x;X];          % [x_0,x_1,...,x_N]
        TH= [TH;nan(nu,1)]; % [th_0,th_1,...,th_N]
    end

    % * Reduction
    N0  = size(T,2);
    stp = ceil(N0/Nmax); 
    idx = 1:stp:N0;
    N   = numel(idx);
    T   = T(:,idx);
    U   = reduce_reshape(U,idx,nu);
    X   = reduce_reshape(X,idx,nx);
    TH  = reduce_reshape(TH,idx,nu);
    Uub = repmat(prob.uub_L,1,N);
    Ulb = repmat(prob.ulb_L,1,N);
    Xub = repmat(prob.xub_U,1,N);
    Xlb = repmat(prob.xlb_U,1,N);

    % * For prestabilized system
    if isfield(prob,'K')
        K = prob.K;
        U = -K*X + U;
    end

    % * Baseline
    if reset || isempty(Ub) || isequal(title,'MPC Simulation')
        Ub = U; Xb = X;
    end

    % * Figure appearance
    fig = figure(ifig); clf; 
    colororder([0,0,1;1,0,0;0,1,0;1,0,1]);
    figx = mod(ifig-1,2); figy = floor((ifig-1)/2);
    figw = 750; figh = 250;
    set(fig,'Position',[(figw+10)*figx 100+(figh+40)*figy+100 figw figh], ...
        'Name',title,'NumberTitle','off','MenuBar','none','ToolBar','none');
    yran = [-1 1];

    ax = subplot(1,3,1);
    plots(ax,T,{U,Ub,Uub,Ulb},'u',yran,ustr);
    % cmpplot(ax,T,Ub,'u^*',cmp);
    
    ax = subplot(1,3,2);
    plots(ax,T,{X,Xb,Xub,Xlb},'x',yran,xstr);
    % cmpplot(ax,T,Xb,'x^*',cmp);

    if ifig ~= 1
    ax = subplot(1,3,3);
    plots(ax,T,{TH},'\theta',yran,{});
    end

    set(findall(fig, '-property', 'FontSize'), 'FontSize', 11);

    savedir = './figs';
    if ~exist(savedir,"dir")
        mkdir(savedir);
    end
    mysaveplot(fig,[savedir,'/fig',num2str(ifig)],[8 2.5]);
end

function plots(ax,X,Ys,str,v,label)
    so = {'.-',':','--','--'}; Lines = {};
    grid(ax,"on"); hold(ax,"on");

    for i=1:numel(Ys)
        Lines{i} = plot(ax,X,Ys{i},so{i});
        ax.ColorOrderIndex = 1;
    end

    v0 = ylim(ax);
    ylim(ax, [min(v0(1),v(1)),max(v0(2),v(2))] );
    ylabel(ax,['$',str,'$'],'Interpreter','latex')
    xlabel(ax,'Time [s]','Interpreter','latex'); 

    legcell = {};
    for i=1:size(Ys{1},1)
        if isempty(label) % default
            if i == 1
            legcell = [legcell(:)', {['$',str,'$']}];
            else
            Lines{1}(i).Annotation.LegendInformation.IconDisplayStyle = 'off';
            end
        else % user defined
            legcell = label;
        end
    end
    if numel(Ys) > 1
        for j=2:size(Ys{2},1)
            Lines{2}(j).Annotation.LegendInformation.IconDisplayStyle = 'off';
        end
        legcell = [legcell(:)', {['$',str,'^*$']}, {'bound'}];
    end
    lgd = legend(ax,legcell,'Interpreter','latex','Orientation','horizontal','Location','northoutside');
    % lgd = legend(ax,legcell,'Interpreter','latex','Location','northoutside');
    lgd.IconColumnWidth = 15;
end

function V = reduce_reshape(V,idx,nr)
    
    if size(V,2) == 1
        V = reshape(V,nr,size(V,1)/nr);
    end
    V = V(:,idx);

end

function [AI,I,gI] = target_set(x,A,b,eps)
    g  = A*x-b;
    [~,Iabs] = sort( -g );
    if eps > 0
        ntgt = sum( g > -eps );
        I = Iabs(1:ntgt);
    else
        ntgt = sum( g > -1e-6 );
        n = max(-eps,ntgt);
        I = Iabs(1:n); 
    end
    AI = A(I,:);
    gI = g(I);
end

% Extract effective bound and build A,b
function [A,b] = vec2Ab(v,n,N,sgn)
% v : upper or lower bound value
% n : dim of bounded valiable
% N : horizon length
% sgn : 1 (upper-bound) or -1 (lower-bound)

    assert(sgn == 1 || sgn == -1);
    if isempty(v)
        A = zeros(0,n*N);
        b = zeros(0,0);
    else
        idx = ~isinf(v);
        I   = eye(n);
        A  = sgn * kron(eye(N), I(idx,:));
        b  = sgn * repmat(v(idx),N,1);
    end
end

function [S,info] = psd_sqrt(A, tol)
% PSD square root S (symmetric, PSD) such that S*S ≈ A (projected)
% Works well for ill-conditioned / nearly-PSD matrices.

    A = (A + A')/2;                      % 対称化

    [V,d] = eig(A,'vector');             % A = V*diag(d)*V'
    if nargin < 2 || isempty(tol)
        tol = max(size(A)) * eps(max(abs(d)));  % 目安（悪条件でも使いやすい）
    end

    d0 = d;
    % 数値誤差レベルの負は 0 扱い（PSD錐への射影）
    d(abs(d) <= tol) = 0;
    d(d < 0) = 0;

    S = V*diag(sqrt(d))*V'; %（diagを明示せず列スケールで）
    % S = (V .* sqrt(d.')) * V';
    S = (S + S')/2;                      % 対称に戻す

    info.tol      = tol;
    info.min_eig  = min(d0);
    info.rank_est = nnz(d > tol);
    info.rel_err  = norm(S*S - A,'fro')/max(1,norm(A,'fro'));
end

function M = cholinv(H)
    R = chol(H); % H = R' * R, R is UT
    opts.UT = true;
    M = linsolve(R,eye(size(R)),opts)'; % inv(H) = M' * M
end

function Msym = sym(M)
    Msym = (M+M')/2;
end

function Hdiag(str,H)
    sig = svd(H);
    sigmin = min(sig);
    fprintf('* min(svd(%s)) = %e, cond(%s) = %e\n', str, sigmin, str, cond(H));
    % disp_vec('svd',sig);
end

function disp_vec(str,s)
    fprintf('    %s:',str);
    fprintf(' %.1e',s);
    fprintf('\n');
end

function [Abar,Bbar] = stacking(A,B,N)
    n  = size(A,1);
    Ai = eye(n);
    Abar = [];
    Bbar = [];
    Bbar0 = [];
    for i = 1:N
        Bi = Ai*B;
        Bbar0 = [Bbar0;Bi];
        Ai = Ai*A;
        Abar = [Abar;Ai];
    end

    O = zeros(size(B));
    Bbari = Bbar0;
    for i = 1:N
        Bbar  = [Bbar, Bbari];
        Bbari = [O; Bbari(1:n*(N-1),:)];
    end
end

function [x,fval,flg,out,lmd] = QP(H,f,A,b,opts)

    % [H,f,A] = relax(H,f,A);

    % [x,lmd,fval,flg,out] = FBRS(H,f,A,b,[],[],1e-6,1e-6,1000);

    if ischar(opts)
        [x,fval,flg,out,lmd] = quadprog(sym(H),f,A,b,[],[],[],[],[],optimoptions('quadprog','Display',opts));
    else
        [x,fval,flg,out,lmd] = quadprog(sym(H),f,A,b,[],[],[],[],[],opts);
    end

    % x = x(1:end-1);
end

function [Hr,fr,Ar] = relax(H,f,A)
    c   = 1e+6;
    sig = max(eig(sym(H)));
    Hr  = blkdiag(H,c*sig);
    fr  = [f;0];
    Ar  = [A,-ones(size(A,1),1)];
end

function opts = qpopts(str)
    opts = optimoptions('quadprog', 'Display',str);
    if isprop(opts,'Algorithm');            opts.Algorithm            = 'interior-point-convex'; end
    % if isprop(opts,'Algorithm');            opts.Algorithm            = 'active-set'; end
    % if isprop(opts,'OptimalityTolerance');  opts.OptimalityTolerance  = 1e-12;  end  % 目的/最適性の許容
    % if isprop(opts,'ConstraintTolerance');  opts.ConstraintTolerance  = 1e-12;  end  % 実行可能性の許容
    % if isprop(opts,'StepTolerance');        opts.StepTolerance        = 1e-15;  end  % ステップ長の許容
    % if isprop(opts,'MaxIterations');        opts.MaxIterations        = 1e4;    end  % 反復上限を増やす
    if isprop(opts,'OptimalityTolerance');  opts.OptimalityTolerance  = 1e-6;  end  % 目的/最適性の許容
    if isprop(opts,'ConstraintTolerance');  opts.ConstraintTolerance  = 1e-6;  end  % 実行可能性の許容
    if isprop(opts,'StepTolerance');        opts.StepTolerance        = 1e-8;  end  % ステップ長の許容
    if isprop(opts,'MaxIterations');        opts.MaxIterations        = 1e3;    end  % 反復上限を増やす
end

%% Backup
%{

    if mode == -1 % -- Single OCP comparison & bound evaluation ----------- 

        % * Solve problems
        % P0(0) = P3
        [u_p0, U_p0,fl_p0] = K_P0(zeros(NU,1),x0);
        fu_p0 = fu(U_p0,x0);
        % P1
        [TH_p1,U_p1,fu_p1] = K_P1(x0);
        % P2
        [TH_p2,U_p2,fu_p2] = K_P2(x0);
        dfu_p2  = dfu(U_p2,x0);
        dfur_p2 = dfur(TH_p2,x0);
        % P2MB
        [TH_p2MB,U_p2M,fu_p2M,mu_p2M] = K_P2M(x0);
        dfu_p2MB  = dfu(U_p2M,x0);
        dfur_p2MB = dfur(TH_p2MB,x0);
    
        % * Optimal values
        fprintf('f*_P0(P3)= %f\n', fu_p0);
        fprintf('f*_P1    = %f\n', fu_p1);
        fprintf('f*_P2    = %f\n', fu_p2);
        fprintf('f*_P2(M) = %f\n', fu_p2M);
        fprintf('--- Performance degradation ------------------------------\n');
        fprintf('f*_P2(M) - f*_P2\n = %f [%.3f%%] (Actual solution [%d-dim])\n',...
                 fu_p2M - fu_p2, 100*(fu_p2M-fu_p2)/fu_p2, NU);
    
        % * Upper bounds
        WTlm_p2MB = -(dfur_p2MB + Aur'*mu_p2M); % imaginaly dual effect
        rho   = min(eig(Hu));  % fu(U;x) is rho-strongly convex
        rho_r = min(eig(Hur)); % fur(Ur;x) is rho_r-strongly convex
    
        % (A) fur(Ur;x) QP min w/ Tcone => dual
        bur0 = bur(x0);
        res_ur = abs(Aur*TH_p2MB-bur0);
        [~,Iabs] = sort(res_ur);
        Ia   = ( res_ur < 1e-6 );
        AurIa = Aur(Ia,:);
        sqHuri = pinv(psd_sqrt(Hur));
        % sqHuri = cholinv(Hur); % inv(Hu) = sqHui' * sqHui
        [nuT,val] = lsqnonneg(sqHuri*AurIa',-sqHuri*dfur_p2MB);
        ub_NNLS = val/2;
        % (A+) extended Tcone
        % Nc = 3; % min # of const. to be considered
        % Na = max(sum(Ia),Nc);
        % I  = Iabs(1:Na);    
        % AurI= Aur(I,:);
        % gI  = AurI*TH_p2MB-bur0(I);
        % Hnu = AurI/Hur*AurI';
        % pnu = AurI/Hur*dfur_p2MB - gI;
        % sqHnu = chol(Hnu); % Hnu = sqHnu'*sqHnu
        % [nuTex,~] = lsqnonneg(sqHnu,-sqHnu/Hnu*pnu); % = nuT if Nc <= Na
        % ub_NNLSex = 1/2*(dfur_p2MB+AurI'*nuTex)'/Hur*(dfur_p2MB+AurI'*nuTex) - nuTex'*gI;
        % fprintf('<= %f [%.3f%%] (fur QP min w/ ex-Tcone [%d-dim]: NNLSQ)\n', ub_NNLSex, 100*(ub_NNLSex)/fu_p2, Na);
        fprintf('<= %f [%.3f%%] (fur QP min w/ Tcone [%d-dim]: NNLSQ)\n', ub_NNLS, 100*(ub_NNLS)/fu_p2, sum(Ia));
        % (A') fu(U;0,x) QP min w/ Tcone => dual
        % Ia   = ( abs(Au*U_p2MB-bu(x0)) < 1e-6 );
        % AuIa = Au(Ia,:);
        % sqHui = cholinv(Hu); % inv(Hu) = sqHui' * sqHui
        % [~,val] = lsqnonneg(sqHui*AuIa',-sqHui*dfu_p2MB);
        % fprintf('<= %f [%.3f%%] (fu QP min w/ Tcone [%d-dim]: NNLSQ)\n', val/2, 100*(val/2)/fu_p2, sum(Ia));
        % (B) dual at MB solution
        % ub_MBdual = 1/2*WTlm_p2MB'/Hur*WTlm_p2MB;
        % fprintf('<= %f [%.3f%%] (dual at MB)\n', ub_MBdual, 100*ub_MBdual/fu_p2);
        
        % fprintf('--- Supplemental -----------------------------------------\n');
        % % phi strong convexity
        % rhoMB = rho_r/norm(W)^2;
        % [~,fval] = QP( rhoMB*W'*W, -WTlm_p2MB, Aur, bur0 - Aur*TH_p2MB, 'none');
        % fprintf('<= %f [%.3f%%] (phi strong convexity w/ full const)\n', - fval, 100*(- fval)/fu_p2);
        % [~,fval] = QP( rhoMB*W'*W, -WTlm_p2MB, AurIa, bur0(Ia,:)*0, 'none');
        % fprintf('<= %f [%.3f%%] (phi strong convexity w/ Tcone: NNLSQ)\n', - fval, 100*(- fval)/fu_p2);
        % fprintf('<= %f [%.3f%%] (phi strong convexity: OPT free)\n', 1/(2*rho_r)*norm(WTlm_p2MB)^2, 100*(1/(2*rho_r)*norm(WTlm_p2MB)^2)/fu_p2);
        % % fu(U;0,x) QP min unconstrained
        % fprintf('<= %f [%.3f%%] (fu QP min: OPT free)\n', 1/2*dfu_p2MB'/Hu*dfu_p2MB, 100*(1/2*dfu_p2MB'/Hu*dfu_p2MB)/fu_p2);
        % % fur(Ur;x) QP min unconstrained
        % fprintf('<= %f [%.3f%%] (fur QP min: OPT free)\n', 1/2*dfur_p2MB'/Hur*dfur_p2MB, 100*(1/2*dfu_p2MB'/Hu*dfu_p2MB)/fu_p2);
%}
