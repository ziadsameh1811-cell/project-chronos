function chronos
% =========================================================================
%  PROJECT CHRONOS - The Simulation of Parallel Futures
%  Monte Carlo simulation of a small virtual city (Math + Probability)
%  City starts with ~200 residents (adjustable, minimum 200).
%
%  MATH (Differential Equations):
%   Population  : 1st-order logistic ODE + demographic noise (SDE)
%                 dP = r*P*(1 - P/K(R)) dt + sqrt(turnover*P*dt)*Z
%   Resources   : 1st-order ODE            dR/dt = g*R*(1 - R/Rmax) - c*P
%   Temperature : 2nd-order damped ODE     T'' + 2*zeta*w*T' + w^2*(T - Ttrend) = noise + shocks
%   Electricity : E = e0*P*(1 + eg*t)*(1 + et*max(T - Tc, 0))*noise
%
%  PROBABILITY (each future has random parameters & random events):
%   - random growth rate, warming rate, consumption  (Normal distribution)
%   - random births/deaths of residents              (demographic noise)
%   - sudden climate shocks                           (Poisson events)
%   - Expected value, Variance, Std, Covariance, Correlation at year 5/10/20
%   - Probability of a resource crisis
%
%  RUN:  >> chronos        (MATLAB R2018b or newer, no toolboxes needed)
% =========================================================================

p = defaultParams();
lastOut = [];  lastStats = [];

% ---------------- Window & layout ----------------
fig  = uifigure('Name','Project Chronos - Simulation of Parallel Futures', ...
                'Position',[60 60 1350 820]);
main = uigridlayout(fig,[1 2]);
main.ColumnWidth = {280,'1x'};

% ---------------- Control panel ("What if...?") ----------------
ctrl = uipanel(main,'Title','What if...?  (scenario controls)');
cg = uigridlayout(ctrl,[21 1]);
cg.RowHeight = [repmat({18,30},1,8) {18,25,35,35,'1x'}];

deg = char(176);
sP0   = addSlider(cg, 1,'Initial residents',         [200 2000], p.P0,        '%.0f people');
sN    = addSlider(cg, 3,'Number of futures (N)',     [100 5000], p.N,         '%.0f');
sR    = addSlider(cg, 5,'Population growth r',       [0 0.08],   p.r0,        '%.3f /yr');
sW    = addSlider(cg, 7,'Warming rate',              [0 0.15],   p.warm,      ['%.3f ' deg 'C/yr']);
sEg   = addSlider(cg, 9,'Electricity demand growth', [0 0.06],   p.eGrowth,   '%.3f /yr');
sC    = addSlider(cg,11,'Resource use per person c', [0.0125 0.125], p.cons,  '%.4f');
sG    = addSlider(cg,13,'Resource regeneration g',   [0 0.15],   p.regen,     '%.3f /yr');
sSh   = addSlider(cg,15,'Climate shock rate',        [0 0.5],    p.shockRate, '%.2f /yr');

lblH = uilabel(cg,'Text','Analysis year:');  lblH.Layout.Row = 17;
ddH  = uidropdown(cg,'Items',{'5','10','20'},'Value','20', ...
                  'ValueChangedFcn',@(~,~) updateViews());
ddH.Layout.Row = 18;

btnRun = uibutton(cg,'Text','Run simulation','FontWeight','bold', ...
                  'ButtonPushedFcn',@(~,~) runSim());
btnRun.Layout.Row = 19;
btnSave = uibutton(cg,'Text','Save results to workspace', ...
                   'ButtonPushedFcn',@(~,~) saveResults());
btnSave.Layout.Row = 20;
status = uilabel(cg,'Text','Ready.','VerticalAlignment','top');
status.Layout.Row = 21;

% ---------------- Results area ----------------
rg = uigridlayout(main,[3 3]);
rg.RowHeight = {'1x','1x',170};

axP = uiaxes(rg); axP.Layout.Row = 1; axP.Layout.Column = 1;
axT = uiaxes(rg); axT.Layout.Row = 1; axT.Layout.Column = 2;
axE = uiaxes(rg); axE.Layout.Row = 1; axE.Layout.Column = 3;
axR = uiaxes(rg); axR.Layout.Row = 2; axR.Layout.Column = 1;
axH = uiaxes(rg); axH.Layout.Row = 2; axH.Layout.Column = 2;
axC = uiaxes(rg); axC.Layout.Row = 2; axC.Layout.Column = 3;

tbl = uitable(rg);    tbl.Layout.Row = 3; tbl.Layout.Column = [1 2];
covTbl = uitable(rg); covTbl.Layout.Row = 3; covTbl.Layout.Column = 3;

runSim();   % first run with default values

% ===================== nested callbacks =====================
    function runSim()
        status.Text = 'Simulating futures...'; drawnow;
        p.P0        = round(sP0.Value);
        p.K0        = 3*p.P0;          % city can hold up to ~3x its start size
        p.N         = round(sN.Value);
        p.r0        = sR.Value;
        p.warm      = sW.Value;
        p.eGrowth   = sEg.Value;
        p.cons      = sC.Value * 200/p.P0;   % keep total use comparable for bigger cities
        p.regen     = sG.Value;
        p.shockRate = sSh.Value;
        lastOut = simulateCity(p);
        updateViews();
    end

    function updateViews()
        if isempty(lastOut), return; end
        out = lastOut;
        h   = str2double(ddH.Value);
        st  = cityStats(out,h);
        lastStats = st;

        % --- fan charts of all parallel futures
        plotFan(axP,out.t,out.P,'Population (residents)',[0.20 0.45 0.80],h);
        plotFan(axT,out.t,out.T,['Avg temperature (' deg 'C)'],[0.85 0.33 0.10],h);
        plotFan(axE,out.t,out.E,'Electricity demand (MWh/yr)',[0.93 0.69 0.13],h);
        plotFan(axR,out.t,out.R,sprintf('Resources | P(crisis by yr %d) = %.1f%%', ...
                h,100*st.pCrisis),[0.30 0.65 0.30],h);

        % --- distribution of population at year h
        cla(axH);
        histogram(axH, st.X(:,1), 40, 'Normalization','pdf', ...
                  'FaceColor',[0.20 0.45 0.80],'EdgeColor','none');
        hold(axH,'on');
        xline(axH, st.mu(1), 'r-', 'E[P]', 'LineWidth',2);
        hold(axH,'off');
        title(axH, sprintf('Population distribution at year %d',h));
        xlabel(axH,'Residents'); ylabel(axH,'Probability density');

        % --- correlation heat-map
        cla(axC);
        names = {'Pop','Temp','Elec','Res'};
        imagesc(axC, st.Rho);
        axC.CLim = [-1 1];
        colormap(axC, redBlue());
        colorbar(axC);
        axC.XTick = 1:4; axC.YTick = 1:4;
        axC.XTickLabel = names; axC.YTickLabel = names;
        axC.YDir = 'reverse';
        axC.XLim = [0.5 4.5]; axC.YLim = [0.5 4.5];
        for i = 1:4
            for j = 1:4
                text(axC, j, i, sprintf('%.2f',st.Rho(i,j)), ...
                     'HorizontalAlignment','center','FontWeight','bold');
            end
        end
        title(axC, sprintf('Correlation matrix (year %d)',h));

        % --- statistics tables
        varNames = {'Population';'Temperature (C)';'Electricity (MWh)';'Resources'};
        tbl.ColumnName = {'Variable','E[X] (mean)','Var(X)','Std(X)','CV = Std/Mean'};
        tbl.Data = [varNames num2cell([st.mu' st.var' st.sd' (st.sd./st.mu)'])];
        covTbl.ColumnName = names;
        covTbl.RowName    = names;
        covTbl.Data       = st.C;

        status.Text = {sprintf('Done: %d parallel futures.',out.p.N), ...
                       sprintf('Start: %d residents.',out.p.P0), ...
                       sprintf('Year %d statistics shown.',h), ...
                       'Tables: mean/variance (left),', 'covariance (right).'};
    end

    function saveResults()
        if isempty(lastOut), return; end
        assignin('base','chronos_out',lastOut);
        assignin('base','chronos_stats',lastStats);
        status.Text = {'Saved to workspace as:','chronos_out, chronos_stats'};
    end
end

% =========================================================================
%                          LOCAL FUNCTIONS
% =========================================================================
function p = defaultParams()
p.N = 2000;  p.years = 20;  p.dt = 0.1;
% population (residents)
p.P0 = 200;  p.K0 = 600;  p.r0 = 0.03;  p.r_sd = 0.01;
p.turnover = 0.04;            % births + deaths per person per year
% resources (abstract units)
p.R0 = 800;  p.Rmax = 1000;  p.regen = 0.05;  p.cons = 0.05;
% temperature (deg C)
p.T0 = 24;  p.warm = 0.04;  p.warm_sd = 0.015;
p.period = 4;  p.zeta = 0.3;  p.Tnoise = 0.5;
p.shockRate = 0.1;  p.shockSize = 1.5;
% electricity (MWh per person per year)
p.e0 = 2;  p.eGrowth = 0.02;  p.eTemp = 0.05;  p.Tcomfort = 22;
end

function out = simulateCity(p)
% Euler(-Maruyama) integration of all N futures at once (vectorised over columns)
t  = 0:p.dt:p.years;   nT = numel(t);   N = p.N;

% random parameters -> every column is a different future
r    = max(p.r0 + p.r_sd*randn(1,N), 0);
warm = p.warm + p.warm_sd*randn(1,N);
c    = max(p.cons*(1 + 0.2*randn(1,N)), 0);
eg   = p.eGrowth + 0.005*randn(1,N);

P = zeros(nT,N);  R = P;  T = P;
P(1,:) = p.P0;  R(1,:) = p.R0;  T(1,:) = p.T0;
v = zeros(1,N);                     % dT/dt
w = 2*pi/p.period;

for k = 1:nT-1
    % carrying capacity shrinks when resources run low
    K  = p.K0*(0.3 + 0.7*R(k,:)/p.R0);
    dP = r.*P(k,:).*(1 - P(k,:)./K);                         % 1st-order ODE
    demo = sqrt(p.turnover*P(k,:)*p.dt).*randn(1,N);         % random births/deaths
    dR = p.regen*R(k,:).*(1 - R(k,:)/p.Rmax) - c.*P(k,:);    % 1st-order ODE
    P(k+1,:) = max(P(k,:) + dP*p.dt + demo, 0);
    R(k+1,:) = min(max(R(k,:) + dR*p.dt, 0), p.Rmax);

    % 2nd-order ODE for temperature (semi-implicit Euler) + random noise
    Ttrend = p.T0 + warm*t(k);
    acc = -2*p.zeta*w*v - w^2*(T(k,:) - Ttrend);
    v   = v + acc*p.dt + p.Tnoise*sqrt(p.dt)*randn(1,N);
    % sudden climate shocks: Poisson events with rate shockRate per year
    shock = rand(1,N) < p.shockRate*p.dt;
    T(k+1,:) = T(k,:) + v*p.dt + shock.*p.shockSize.*(0.5 + rand(1,N));
end

P = round(P);                       % residents are whole people
E = p.e0 * P .* (1 + eg.*t') .* (1 + p.eTemp*max(T - p.Tcomfort,0)) ...
    .* (1 + 0.03*randn(nT,N));

out.t = t;  out.P = P;  out.R = R;  out.T = T;  out.E = E;  out.p = p;
end

function st = cityStats(out,h)
[~,k] = min(abs(out.t - h));
X = [out.P(k,:)' out.T(k,:)' out.E(k,:)' out.R(k,:)'];   % N x 4 samples
st.year = h;
st.X    = X;
st.mu   = mean(X);          % Expected value
st.var  = var(X);           % Variance
st.sd   = std(X);           % Standard deviation
st.C    = cov(X);           % Covariance matrix
st.Rho  = corrcoef(X);      % Correlation matrix
st.pCrisis = mean(out.R(k,:) < 0.2*out.p.Rmax);   % P(resources < 20%)
end

function plotFan(ax,t,Y,ttl,col,h)
cla(ax); hold(ax,'on');
Q = quantiles(Y,[0.05 0.25 0.5 0.75 0.95]);
fill(ax,[t fliplr(t)],[Q(:,1)' fliplr(Q(:,5)')],col,'FaceAlpha',0.15,'EdgeColor','none');
fill(ax,[t fliplr(t)],[Q(:,2)' fliplr(Q(:,4)')],col,'FaceAlpha',0.30,'EdgeColor','none');
nS = min(15,size(Y,2));
plot(ax,t,Y(:,1:nS),'Color',[0.65 0.65 0.65],'LineWidth',0.5);   % sample futures
plot(ax,t,mean(Y,2),'Color',col*0.7,'LineWidth',2);              % expected path
xline(ax,h,'k--');
hold(ax,'off'); grid(ax,'on');
title(ax,ttl); xlabel(ax,'Year');
end

function Q = quantiles(Y,qs)
% percentiles without the Statistics Toolbox
S = sort(Y,2);  N = size(Y,2);
idx = max(1, min(N, round(qs*N)));
Q = S(:,idx);
end

function s = addSlider(g,row,txt,lims,val,fmt)
lbl = uilabel(g,'Text',sprintf(['%s: ' fmt],txt,val));
lbl.Layout.Row = row;
s = uislider(g,'Limits',lims,'Value',val,'MajorTicks',[],'MinorTicks',[]);
s.Layout.Row = row+1;
s.ValueChangingFcn = @(~,evt) set(lbl,'Text',sprintf(['%s: ' fmt],txt,evt.Value));
s.ValueChangedFcn  = @(src,~) set(lbl,'Text',sprintf(['%s: ' fmt],txt,src.Value));
end

function cmap = redBlue()
n = 32;
cmap = [linspace(0.2,1,n)' linspace(0.4,1,n)' ones(n,1);
        ones(n,1) linspace(1,0.3,n)' linspace(1,0.3,n)'];
end
