function out = Quadrotor_plot(out,varargin)
%%
    Nmax = 300; % maximum plot points
    N0  = size(out.T,2);
    stp = max(1,round(N0/Nmax)); 
    idx = 1:stp:N0;

    T    = out.T(:,idx);
    U    = out.U(:,idx);
    X    = out.X(:,idx);    
    Pos  = out.Y(1:3,idx);
    Posr = out.Yr(1:3,idx);
    Rot  = out.Y(7:15,idx) + [1;0;0;0;1;0;0;0;1];
    Rotx = Rot(1:3,:)./vecnorm(Rot(1:3,:));
    out.Fu   = out.FU(:,idx);
    out.Fl   = out.FL(:,idx);
    out.Gu   = out.GU(:,idx);
    out.Gl   = out.GL(:,idx);
    out.Fu_mean = mean(out.Fu,"omitnan");
    out.Fl_mean = mean(out.Fl,"omitnan");
    out.Gu_vio  = max(max(out.Gu,0));
    out.Gl_vio  = max(max(out.Gl,0));
    out.Fu_feas = mean(out.Fu(out.Gu_vio<1e-4),"omitnan");
    out.Gu_mean = mean(out.Gu_vio,"omitnan");

    % * Cost function
    xt = out.prob.xt; ut = out.prob.ut;
    xs = out.prob.xs; us = out.prob.us;
    % Xtil = X - out.prob.xt;
    % Util = U - out.prob.ut;
    xub = out.prob.xub_U;
    Q  = out.prob.Qx_U;
    R  = out.prob.R_U;
    lu = @(x,u) 1/2*((x-xt)'*Q*(x-xt) + (u-ut)'*R*(u-ut));
    gu = @(x,u) max(max(x-xub,0));
    out.lu = []; out.gu = [];
    for i = 1:numel(T)
        % x = X(:,i); u = U(:,i);
        out.lu(i) = lu(X(:,i),U(:,i));
        out.gu(i) = gu(X(:,i),U(:,i));
    end
    out.lu_mean = mean(out.lu,"omitnan");
    out.gu_mean = mean(out.gu,"omitnan");
    out.lu_feas = mean(out.lu(out.gu<1e-4),"omitnan");
    out.lu_inf  = lu(xs,us);
    out.gu_inf  = gu(xs,us);

    cmp = false;
    id  = out.mode;
    if nargin == 2
        cmp = varargin{1};
        id  = 99;
    end
    
    cost_plot( 200+id, out, T, cmp);
    traj_plot( 100+id, out, T, Pos, Posr, Rot, Rotx, cmp);
    
end

function cost_plot(id,out,T,cmp)
    
    fig = figure(id);
    if ~cmp
        clf(id,'reset');
        fprintf('[Average performance]\n');
        fprintf('* Stage-wise:\n Average cost = %.5e\n (Exclude violation = %.5e)\n', out.lu_mean, out.lu_feas);
        fprintf(' Constraint violation = %.5e \n', out.gu_mean);
        fprintf('* Horizon:\n Average cost = %.5e\n (Exclude violation = %.5e)\n', out.Fu_mean, out.Fu_feas);
        fprintf(' Constraint violation = %.5e \n', out.Gu_mean);
    end
    co  = colororder;
    nplot = callcount(fig,out);

    % scale = 0.5*10^floor(log10(max(out.lu)-min(out.lu)));
    % flim  = scale*ceil(max(out.lu)/scale);

    subplot(2,1,1)
    plot(T,out.lu, '-','Color',co(nplot,:)); hold on; grid on;
    % plot(T,FU,'-','Color',co(nobj,:));
    plot(T,repmat(out.lu_mean,1,numel(T)),':','Color',co(nplot,:));
    ylabel({'Stage cost','$\ell(x,u)$'},'Interpreter','latex');
    ylimnow = ylim;
    ylim([0, ylimnow(2)]);
        % title(['mean(f(k)) = ',num2str(fmean)]);

    subplot(2,1,2)
    plot(T,out.gu, '-','Color',co(nplot,:)); hold on; grid on;
    ylabel({'Constraint violation','max$\{g(x,u),0\}$'},'Interpreter','latex');

    % subplot(3,1,3)
    % plot(T,out.Fu, '-','Color',co(nplot,:)); hold on; grid on;
    % % plot(T,FU,'-','Color',co(nobj,:));
    % plot(T,repmat(out.Fu_mean,1,numel(T)),':','Color',co(nplot,:));
    % ylabel({'Total cost','$F_u(U)$'},'Interpreter','latex');
    % ylimnow = ylim;
    % ylim([0, ylimnow(2)]);

    xlabel('Time [s]','Interpreter','latex');

end

function traj_plot(id,out,T,P,Pr,R,Rx,cmp)

    fig  = figure(id);
    if ~cmp; clf(id,'reset'); end
    co   = colororder; 
    nobj = callcount(fig,out);

    % * Trajectory
    plot3(P(1,:),P(2,:),P(3,:),'-','Color',co(nobj,:));
    hold on; grid on; axis square; axis equal; 
    xlabel('$x$ [m]','Interpreter','latex'); ylabel('$y$ [m]','Interpreter','latex'); zlabel('$z$ [m]','Interpreter','latex');
    ax = gca;
    skp = round(numel(T)/(2*T(end))); % 0.5 s
    idx = 1:skp:numel(T);
    % plot3(P(1,idx),P(2,idx),P(3,idx),'.','MarkerSize',10,'Color',co(nobj,:)); % time marker

    % * Position and posture
    quiver3(P(1,1),P(2,1),P(3,1),Rx(1,1),Rx(2,1),Rx(3,1),0.1,'ob','LineWidth',1,'MarkerSize',5,'UserData',[T;P;Rx],'Color',co(nobj,:));
    hObj = findall(fig, 'Type', 'Quiver');

    % * Target
    if nobj == 1
        xs = out.prob.xs; xt = out.prob.xt;
        plot3(xs(1),xs(2),xs(3),'or','MarkerSize',15);
        plot3(xt(1),xt(2),xt(3),'xr','MarkerSize',15);
        % plot3(Pr(1,:),Pr(2,:),Pr(3,:),':xr');
        % plot3(Pr(1,end),Pr(2,end),Pr(3,end),':xr');
    end

    % * Const
    xub = out.prob.xub_U;
    xrange = [xlim(ax);ylim(ax);zlim(ax)];
    xmax = xrange(:,2); xmin = xrange(:,1);
    delete(findall(fig, 'Type', 'Patch'));
    
    xub_idx = ~isinf(xub);
    if ~isinf(xub(1))
        x1p = [ xub(1),xmin(2),xmin(3);...
                xub(1),xmin(2),xmax(3);...
                xub(1),xmax(2),xmax(3);...
                xub(1),xmax(2),xmin(3)];
        p1 = patch('Vertices', x1p, 'Faces', [1 2 3 4], 'FaceColor', co(5,:), 'FaceAlpha', 0.2, 'EdgeColor', co(5,:), 'LineStyle',':');
    end
    if ~isinf(xub(2))
        x2p = [ xmin(1),xub(2),xmin(3);...
                xmin(1),xub(2),xmax(3);...
                xmax(1),xub(2),xmax(3);...
                xmax(1),xub(2),xmin(3)];
        p2 = patch('Vertices', x2p, 'Faces', [1 2 3 4], 'FaceColor', co(5,:), 'FaceAlpha', 0.2, 'EdgeColor', co(5,:), 'LineStyle',':');
    end
    if ~isinf(xub(3))
        x3p = [ xmin(1),xmin(2),xub(3);...
                xmin(1),xmax(2),xub(3);...
                xmax(1),xmax(2),xub(3);...
                xmax(1),xmin(2),xub(3)];
        p3 = patch('Vertices', x3p, 'Faces', [1 2 3 4], 'FaceColor', co(5,:), 'FaceAlpha', 0.2, 'EdgeColor', co(5,:), 'LineStyle',':');        
    end

    % NR  = 50;
    % skp = max(1,round(N0/NR));
    % idxR= 1:skp:N0;
    % 
    % x = out.Y(1,idxR);
    % y = out.Y(2,idxR);
    % z = out.Y(3,idxR);
    % R = out.Y(7:15,idxR) + [1;0;0;0;1;0;0;0;1];
    % Rx= R(1:3,:)./vecnorm(R(1:3,:));
    % vx= Rx(1,:);
    % vy= Rx(2,:);
    % vz= Rx(3,:);
    % quiver3(x,y,z,vx,vy,vz,0.3,'-b');

    % * Control UI
    ypos = 0.01; dy = 0.05; fs = 9;
    if ~cmp
    uicontrol(fig,'Style','pushbutton','Units','normalized','FontSize', fs,...
            'String','Compare','Position',[0.73 ypos 0.10 dy], ... 
            'Callback', @(src,evt) Quadrotor_plot(out,true));
    end
    playbtn = uicontrol(fig,'Style','pushbutton','Units','normalized','FontSize', fs,...
            'String','Play','Position',[0.83 ypos 0.08 dy], ... 
            'Callback', @(src,evt) runAnim(hObj, fig, ax, src, []));   
    uicontrol(fig,'Style','pushbutton','Units','normalized','FontSize', fs,...
            'String','Save','Position',[0.91 ypos 0.08 dy], ... 
            'Callback', @(src,evt) Quadrotor_save(hObj, fig, ax, playbtn, out));    

    % * View UI 
    ypos = ypos + dy;
    uicontrol(fig,'Style','text','Units','normalized','FontSize',fs,'HorizontalAlignment','left',...
                  'String','View','Position',[0.73 ypos 0.06 dy]);
    uicontrol(fig,'Style','pushbutton','Units','normalized','FontSize', fs,...
            'String','xy','Position',[0.79 ypos 0.04 dy], ... 
            'Callback', @(src,evt) view(ax,[0 0 1]));
    uicontrol(fig,'Style','pushbutton','Units','normalized','FontSize', fs,...
            'String','xz','Position',[0.83 ypos 0.04 dy], ... 
            'Callback', @(src,evt) view(ax,[0 -1 0]));
    uicontrol(fig,'Style','pushbutton','Units','normalized','FontSize', fs,...
            'String','yz','Position',[0.87 ypos 0.04 dy], ... 
            'Callback', @(src,evt) view(ax,[-1 0 0]));
    uicontrol(fig,'Style','pushbutton','Units','normalized','FontSize', fs,...
            'String','Reset','Position',[0.91 ypos 0.08 dy], ... 
            'Callback', @(src,evt) update_pos(1,hObj,ax,true));

    % * MPC Run UI
    if ~cmp
    modestr = ["-1","0","1","2","3","10","20"];
    ypos = ypos + dy;
    MPCfunc = str2func(out.filename);
    uicontrol(fig,'Style','text','Units','normalized','FontSize',fs,'HorizontalAlignment','left',...
                  'String','MPC mode','Position',[0.73 ypos 0.11 dy]);
    modelist = uicontrol(fig,'Style','popupmenu','Units','normalized','FontSize', fs,...
                  'String',{'-1','0','1','2','3','10','20'},'Position',[0.84 ypos 0.07 dy], ... 
                  'Value',find(matches(modestr,num2str(out.mode))));
    uicontrol(fig,'Style','pushbutton','Units','normalized','FontSize', fs,...
                  'String','Run','Position',[0.91 ypos 0.08 dy], ... 
                  'Callback', @(src,evt) MPCfunc(str2double(modelist.String{modelist.Value})));
    end

end

function runAnim(hObj, fig, ax, btn, filename)
    % Do nothing if fig is closed
    if ~isvalid(fig); return; end

    % Open videowriter
    T  = hObj(1).UserData(1,:);
    dt = T(2) - T(1);
    if ~isempty(filename)
        v = VideoWriter([filename,'.avi'],'Uncompressed AVI');  
        v.FrameRate = 1/dt;
        open(v);
    end

    % Disable button to prevent double click
    set(btn, 'Enable', 'off');

    % Draw animation
    for k = 1:numel(T)
        update_pos(k,hObj,ax,false);
        if ~isempty(filename)
            % drawnow;
            frame = getframe(fig);
            writeVideo(v, frame);
        else
            drawnow limitrate;
            pause(dt);
        end
    end

    if ~isempty(filename); close(v); end

    % Enable again
    if isvalid(btn); set(btn, 'Enable', 'on'); end
end

function update_pos(k,hObj,ax,reset)
    
    for i = 1:numel(hObj)
        Data = hObj(i).UserData;
        T  = Data(1,:);
        P  = Data(2:4,:);
        Rx = Data(5:7,:);
        set(hObj(i),'XData', P(1,k), ...
                    'YData', P(2,k), ...
                    'ZData', P(3,k), ...
                    'UData', Rx(1,k), ...
                    'VData', Rx(2,k), ...
                    'WData', Rx(3,k));
    end

    if reset
        title(ax,[]);
        view(ax,3);
    else
        % title(ax,sprintf('t = %0.2f s, pos = [% .2f; % .2f; % .2f]    ',...
        %           T(k),P(1,k),P(2,k),P(3,k)));
        title(ax,sprintf('t = %0.2f s',T(k)));
    end
end

function Quadrotor_save(hObj, fig_traj, ax, btn, out)

    % * Output setting 
    unit    = 'inches';
    figsize = [4 4]; 

    % * Get directory
    savepath = uigetdir('./figs/','Select Folder to Save Figures');
    if isequal(savepath,0); return; end

    % * Save data
    
    % ============= Save trajectory plot w/ animation =====================
    set_property(fig_traj);

    % * Get & hide uicontrol
    hUI = findall(fig_traj, 'Type', 'uicontrol');
    set(hUI, 'Visible', 'off');

    % * Save 
    % - current camera angle
    save_trajectory(fig_traj,'user_angle');
    % - xy angle
    view(ax,[0 0 1]);
    save_trajectory(fig_traj,'xy');
    % - xz angle
    view(ax,[0 -1 0]);
    save_trajectory(fig_traj,'xz');
    % - yz angle
    view(ax,[-1 0 0]);
    save_trajectory(fig_traj,'yz');

    % * Show uicontrol
    set(hUI, 'Visible', 'on');

    % ============= Save performance plot & data ==========================
    fig_perf = figure(fig_traj.Number+100);
    set_property(fig_perf);
    save_fig(fig_perf,'performance');
    data     = fig_traj.UserData.out;
    save([savepath,'/data.mat'], "data");

    function set_property(fig)
        set(fig,'PaperUnits',unit,'PaperSize',figsize,'PaperPosition',[0 0 figsize]);
        fig.Renderer = 'painters';
    end

    function save_trajectory(fig,name)
        filename = save_fig(fig,name);
        runAnim(hObj, fig, ax, btn, filename);
        update_pos(1,hObj,ax,true)
    end

    function filename = save_fig(fig,name)
        filename = [savepath,'/',name]; % w/o extension
        saveas(fig,[filename,'.fig'],'fig');
        saveas(fig,[filename,'.emf'],'emf');
        saveas(fig,[filename,'.png'],'png');
        saveas(fig,[filename,'.pdf'],'pdf');
    end

end

function nplot = callcount(fig,out)
    if isempty(fig.UserData)
        fig.UserData = struct('nplot',1,'out',out);
        nplot = 1;
    else
        nplot = fig.UserData.nplot + 1;
        fig.UserData.nplot = nplot;
        fig.UserData.out   = {fig.UserData.out, out};
    end
end

function co = colororder
    co = [  0.00  0.00  1.00;   % Blue
            0.00  0.50  0.00;   % Green
            1.00  0.00  0.00;   % Red
            0.00  0.75  0.75;   % Cyan
            0.75  0.00  0.75;   % Magenta
            0.75  0.75  0.00;   % Yellow
            0.25  0.25  0.25];  % Gray
end