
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

e2 = errorbar(1:numel(idx),D2_act,D2_neg,D2_pos);
e2.Marker = 'o';
e2.LineStyle = ':';
e2.MarkerSize = 3;
e2.MarkerFaceColor = 'b';
e2.Color = 'b';
% e.CapSize = 15;
e2ex = stem(D2_ex,'xb');
e2ex.LineStyle = 'none';

e0 = errorbar(1,D0_act,D0_neg,D0_pos);
e0.Marker = 'o';
e0.MarkerSize = 3;
e0.MarkerFaceColor = 'r';
e0.LineStyle = 'none';
e0.Color = 'r';
e0ex = stem(D0_ex,':xr');
e0ex.LineStyle = 'none';

e1 = plot(1:numel(idx),D1_act,'o:m');
e1.MarkerSize = 3;
e1.MarkerFaceColor = 'm';

plot([0,numel(idx)+1],repmat(V2Mst-V2,2),'-g')
stem(0,'_b');

xlabel('Move-blocking $M_i$','Interpreter','latex')
ylabel('Performance degradation and bounds','Interpreter','latex')

eps = num2str(Results{1}.eps);
legend({'$0 \leq V_2(M_i)-V_2 \leq \Delta(T\Phi^\star)$',...
        ['$\Delta_{\varepsilon}(T\Phi^\star) \ (\varepsilon = ', eps ,')$'],...
        '$0 \leq V_0-V_2 \leq \Delta(\Theta^\star) $',...
        ['$\Delta_{\varepsilon}(\Theta^\star) \ (\varepsilon = ', eps ,')$'],...
        '$V_1(M_i)-V_2$','$V_2(M^\star)-V_2$'},'Interpreter','latex')

% ylim([0.98 1.14])
xlim([0 numel(idx)+1]) 
ax.XTick = 1:numel(idx);
ax.XTickLabels = num2cell(idx);
ax.XTickMode = 'manual';

sz = 10; 
fig = gcf;
set(findall(fig, '-property', 'FontSize'), 'FontSize', sz);

mysaveplot(fig,'./figs/MB',[4 4]);