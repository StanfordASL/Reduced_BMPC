
function [Zx,Zu] = static_subspace(A,B)
    nx = size(A,1);
    nu = size(B,2);
    I  = eye(nx);

    % * Static subspace analysis ----------------------------
    reltol = 1e-12;
    S = [I-A, -B];
    [rS,svd_S,tol] = rank_svd_tol(S,reltol);
    dof = nx + nu - rS; % DoF of stable pair (x,u)
    
    fprintf('[Static subspace analysis] (reltol = %.2e)\n', reltol);
    fprintf('* rank(I-A) = %d / %d \n', rank_svd_tol(I-A,reltol), nx );
    disp_vec('svd',svd(I-A));
    
    fprintf('* rank([I-A,-B]) = %d / %d (must = %d)\n', rS, nx, nx);
    disp_vec('svd',svd_S);
    
    [UM,SM,VM] = svd(S);
    Z  = VM(:,rS+1:end);
    Zx = Z(1:nx,:);
    Zu = Z(nx+1:end,:);
    
    fprintf('* rank(Z) = %d ( [xs;us] = Z*theta, theta in R^%d )\n', dof, dof);
    disp_vec('vecnorm(Zx)',vecnorm(Zx));
    disp_vec('vecnorm(Zu)',vecnorm(Zu));
    
end

function [r,svd_A,tol] = rank_svd_tol(A,reltol)
    svd_A = svd(A);
    svd_A_max = max(svd_A);
    tol = reltol * svd_A_max;
    r   = sum(svd_A >= tol);
end

function disp_vec(str,s)
    fprintf('    %s:',str);
    fprintf(' %.1e',s);
    fprintf('\n');
end