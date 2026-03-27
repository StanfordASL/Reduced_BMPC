
% * Horizon length and plot indeces of Mi
% - toy example
N   = 10;
idx = 1:N; 
% - quadrotor
N   = 30;
idx = [1:15,20,25,30]; % for quadrotor

% * Solve
Results = {};
for i = 1:N
    Results{i} = bilvlMPC(-1,i);
end

%%
f = []; d2 = [];
for i = 1:N
    V2M(i) = Results{i}.V2M;
    V1M(i) = Results{i}.V1M;
    d2(i)   = Results{i}.d2;
    d2ex(i) = Results{i}.d2_ex;
end

V2     = Results{1}.V2;
V2Mst  = Results{1}.V2Mst;
V0     = Results{1}.V0;
V1M    = V1M(idx);
V2M    = V2M(idx);
d2     = d2(idx);
d2ex   = d2ex(idx);

D0_act = V0 - V2;
D0_dlt = Results{1}.d0;
D0_ex  = Results{1}.d0_ex;
D0_neg = D0_act;
D0_pos = D0_dlt - D0_act;

D1_act = V1M - V2;

D2_act = V2M - V2;
D2_dlt = d2;
D2_ex  = d2ex;
D2_neg = D2_act;
D2_pos = D2_dlt - D2_act;

close all
figure(1000)
% stem(nMBd,':+b');
hold on
ax = gca;
ax.YGrid = 'on';

dummy2 = plot(NaN, NaN, 'LineStyle', 'none', 'Marker', 'none', ...
    'DisplayName', '--- Data ---');
% e2 = errorbar(1:numel(idx),D2_act,D2_neg,D2_pos);
e2 = plot(1:numel(idx),D2_act,'b-');
e2.Marker = 'o';
e2.LineWidth = 1;
e2.MarkerSize = 8;
% e2.MarkerFaceColor = 'b';
e2.Color = 'b';
e2delta = stem(1:numel(idx),D2_dlt,':_b','LineWidth',1,'MarkerSize',9);

% e.CapSize = 15;
e2ex = stem(1:numel(idx),D2_ex,':xb','LineWidth',1,'MarkerSize',9);
% e2ex.LineStyle = 'none';
e2M = plot([0,numel(idx)+1],repmat(V2Mst-V2,[1 2]),'--b','LineWidth',1);

dummy1 = plot(NaN, NaN, 'LineStyle', 'none', 'Marker', 'none', ...
    'DisplayName', '--- Data ---');
e1 = plot(1:numel(idx),D1_act,'o-','Color',[0 0.5 0]);
e1.MarkerSize = 8;
% e1.MarkerFaceColor = 'm';
e1.LineWidth = 1;

dummy0 = plot(NaN, NaN, 'LineStyle', 'none', 'Marker', 'none', ...
    'DisplayName', '--- Data ---');
e0 = plot(1,D0_act,'LineWidth',1);
e0.Marker = 'o';
e0.MarkerSize = 8;
% e0.MarkerFaceColor = 'r';
e0.LineStyle = 'none';
e0.Color = 'r';
e0delta = stem(1,D0_dlt,':_r','LineWidth',1,'MarkerSize',9);
e0ex = stem(1,D0_ex,':xr','LineWidth',1,'MarkerSize',9);
% e0ex.LineStyle = 'none';


stem(0,'_b');

xlabel('Move-blocking $M_i$','Interpreter','latex')
ylabel('Performance degradation and bounds','Interpreter','latex')

eps = num2str(Results{1}.eps);
legend({'----------- $\mathbf{P}_2$ -----------',...
        'Degradation: $V_2(M_i)-V_2$',...
        'Upper bound: $\Delta(T\Phi^\star)$',...
        ['Tighter bound: $\Delta_{\varepsilon}(T\Phi^\star) \ (\varepsilon = ', eps ,')$'],...
        'Degradation: $V_2(M^\star)-V_2$',...
        '----------- $\mathbf{P}_1$ -----------',...
        'Degradation: $V_1(M_i)-V_2$',...
        '----------- $\mathbf{P}_0$ -----------',...
        'Degradation: $V_0-V_2$',...
        'Upper bound: $\Delta(\Theta^\star) $',...
        ['Tighter bound: $\Delta_{\varepsilon}(\Theta^\star) \ (\varepsilon = ', eps ,')$']},'Interpreter','latex')

% ylim([0.98 1.14])
xlim([0 numel(idx)+1]) 
ax.XTick = 1:numel(idx);
ax.XTickLabels = num2cell(idx);
ax.XTickMode = 'manual';

sz = 10; 
fig = gcf;
set(findall(fig, '-property', 'FontSize'), 'FontSize', sz);

mysaveplot(fig,'./figs/MB',[5 3.5]);
