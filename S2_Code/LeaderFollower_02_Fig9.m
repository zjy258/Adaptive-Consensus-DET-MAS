function LeaderFollower_02_Fig9_Unified(mode,dt)
% Fig. 9: leader-follower tracking errors (three state components).
% Reconstructed from the preceding RK4/event-reset simulation framework.
% No fitted trajectories, forced convergence, or preset event counts.
% Run:
%   LeaderFollower_02_Fig9_Unified
%   LeaderFollower_02_Fig9_Unified('reference',0.001)
%   LeaderFollower_02_Fig9_Unified('tuned7s',0.001)
% tuned20s: latest Fig. 14-16 supplementary pinning parameters.
% reference: earlier Fig. 7-13 and Fig. 10-11 parameters.
% tuned7s: earlier exploratory Fig. 9 parameter set.
% Use ONE mode consistently for all leader-follower comparison figures.
% Pinning parameters are supplementary settings, not claimed manuscript values.

if nargin<1, mode='tuned20s'; end
if nargin<2, dt=0.001; end
Tend=20;
if ~isscalar(dt) || ~isfinite(dt) || dt<=0 || dt>0.001 || ...
        abs(round(Tend/dt)*dt-Tend)>1e-10
    error('Use a positive dt <= 0.001 s that divides 20 s.');
end
clc;
N=6;
A=[0 1 0;0 0 1;0 -1 0];
B=[0;0;1];
Q=eye(3);
P=[2.436358826845201 1.967922166573262 1;
   1.967922166573262 3.794564541075101 1.436358826845201;
   1 1.436358826845201 1.967922166573262];
K=B'*P;
Gamma=K'*K;
if norm(P*A+A'*P-P*B*B'*P+Q,'fro')>1e-10
    error('Riccati residual exceeds tolerance.');
end

% Leader-follower initial states (not the leaderless initial states).
x0=[0.5;0.3;0.1];
X0=[0.42 -0.44 0.92 -0.86 1.23 -0.68;
    1.23 0.57 -0.91 1.24 -0.57 0.12;
    -0.57 0.12 1.23 -0.67 0.91 -0.46];
Z0=X0-repmat(x0,1,N);
c0=0.01;
kappa=0.3;
delta=1;
mu=0.05;
nu=0.3;
rho=0.3;
tol=0.1;

% Supplementary leader-edge parameters. Do not tune manuscript parameters.
if strcmp(mode,'tuned20s')
    pin_initial=[0.14;0.08;0.12];
    pin_kappa=[1.05;0.18;0.65];
elseif strcmp(mode,'reference')
    pin_initial=[0.21;0.11;0.17];
    pin_kappa=[1.58;0.27;0.89];
elseif strcmp(mode,'tuned7s')
    pin_initial=[0.330477;0.168628;0.132279];
    pin_kappa=[1.83024;0.210417;0.981923];
else
    error('Mode must be tuned20s, reference, or tuned7s.');
end

% Eight undirected follower edges and three leader edges.
edges=[1 2;1 3;1 4;1 6;2 3;3 5;4 6;5 6];
pins=[1;3;5];
M=size(edges,1);
G=zeros(N,M+length(pins));
for j=1:M
    G(edges(j,1),j)=1;
    G(edges(j,2),j)=-1;
end
for j=1:length(pins)
    G(pins(j),M+j)=1;
end
W=abs(G);
C0=[c0*ones(M,1);pin_initial];
kappa_all=[kappa*ones(M,1);pin_kappa];

% Z(:,i)=x_i-x_0. H(:,i)=hat(x_i)-x_0.
% The leader has autonomous dynamics and exact state at pinned nodes.
% In these coordinates, its tracking error is zero.
[t,E_hist,C_hist,event_count,event_log,settleTime,maxError]= ...
    simulate_case(A,B,K,G,W,Z0,C0,kappa_all,delta,mu,nu,rho,Tend,dt,tol);

fprintf('Configuration: %s\n',mode);
fprintf('Simulation time: %.3f s, step: %.9f s\n',Tend,dt);
fprintf('Follower    Dynamic events\n');
for i=1:N
    fprintf('%d           %d\n',i,event_count(i));
end
fprintf('Total dynamic events: %d\n',sum(event_count));
if isfinite(settleTime)
    fprintf('Componentwise settling time (tolerance %.3g): %.6f s\n',tol,settleTime);
else
    fprintf('Tolerance not maintained through the final sample.\n');
end
fprintf('Final maximum component error: %.12g\n',maxError(end));
fprintf('Initial broadcasts are excluded from event counts.\n');

% Save actual numerical data before plotting.
prefix=['Fig9_' mode '_' num2str(round(dt*1e6)) 'us'];
fid=fopen([prefix '_Tracking_Error.csv'],'w');
if fid<0,error('Cannot open tracking-error CSV.');end
fprintf(fid,'Time_s');
for j=1:3
    for i=1:N
        fprintf(fid,',x%d%d_minus_x0%d',i,j,j);
    end
end
fprintf(fid,',MaxAbsError\n');
for k=1:length(t)
    fprintf(fid,'%.12g',t(k));
    fprintf(fid,',%.15g',E_hist(k,:));
    fprintf(fid,',%.15g\n',maxError(k));
end
fclose(fid);
fid=fopen([prefix '_Event_Log.csv'],'w');
if fid<0,error('Cannot open event-log CSV.');end
fprintf(fid,'Follower,Event,Time_s\n');
for k=1:size(event_log,1)
    fprintf(fid,'%d,%d,%.9f\n',event_log(k,1),event_log(k,2),event_log(k,3));
end
fclose(fid);
fid=fopen([prefix '_Coupling.csv'],'w');
if fid<0,error('Cannot open coupling CSV.');end
fprintf(fid,'Time_s,c12,c13,c14,c16,c23,c35,c46,c56,c10,c30,c50\n');
for k=1:length(t)
    fprintf(fid,'%.12g',t(k));
    fprintf(fid,',%.15g',C_hist(k,:));
    fprintf(fid,'\n');
end
fclose(fid);
try
    save([prefix '_Result.mat'],'t','E_hist','C_hist','event_count', ...
        'event_log','settleTime','maxError','A','B','P','Q','K','Gamma', ...
        'X0','x0','Z0','G','W','edges','pins','C0','kappa_all', ...
        'c0','kappa','pin_initial','pin_kappa','delta','mu','nu','rho', ...
        'Tend','dt','tol','mode');
catch
    fprintf('MAT export unavailable; CSV outputs are retained.\n');
end

% Fig. 9: three independent subplots, no manual axes Position changes.
% Use the same follower colors in all panels; legends inside the axes.
colors=[0.00 0.20 1.00;
        0.90 0.00 0.00;
        0.82 0.00 0.82;
        0.00 0.60 0.00;
        0.18 0.18 0.18;
        0.00 0.65 0.75];
figure(9);clf;
set(gcf,'Color','w','Position',[80 60 1150 820]);
for j=1:3
    subplot(3,1,j);
    hold on;
    labels=cell(1,N);
    for i=1:N
        col=(j-1)*N+i;
        plot(t,E_hist(:,col),'-','Color',colors(i,:),'LineWidth',1.3);
        labels{i}=sprintf('x_{%d%d}-x_{0%d}',i,j,j);
    end
    xlim([0 Tend]);
    ylabel(sprintf('x_{i%d}(t)-x_{0%d}(t)',j,j));
    if j==3,xlabel('t/s');end
    set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1);
    try
        set(gca,'XTick',0:2:Tend);
    catch
    end
    box on;grid on;
    try
        lg=legend(labels,'Location','northeast');
        set(lg,'FontName','Times New Roman','FontSize',10);
    catch
        legend(labels);
    end
    hold off;
end
try
    print(gcf,[prefix '_600dpi.tif'],'-dtiff','-r600');
    fprintf('TIFF exported: %s_600dpi.tif\n',prefix);
catch
    fprintf('TIFF export unavailable; use the Syslab graphics export menu at 600 dpi.\n');
end
end

function [t,E_hist,C_hist,event_count,event_log,settleTime,maxError]= ...
    simulate_case(A,B,K,G,W,Z0,C0,kappa_all,delta,mu,nu,rho,Tend,dt,tol)
N=size(Z0,2);
nSteps=round(Tend/dt);
t=(0:nSteps)'*dt;
Z=Z0;
H=Z0;
C=C0;
E_hist=zeros(nSteps+1,3*N);
C_hist=zeros(nSteps+1,length(C0));
event_count=zeros(1,N);
event_log=zeros(N*nSteps,3);
nLogged=0;
E_hist(1,:)=reshape(Z',1,3*N);
C_hist(1,:)=C';

for k=1:nSteps
    % RK4: integrate the error dynamics, predictor and adaptive weights.
    [z1,h1,c1]=rhs(Z,H,C,A,B,K,G,kappa_all);
    [z2,h2,c2]=rhs(Z+dt/2*z1,H+dt/2*h1,C+dt/2*c1,A,B,K,G,kappa_all);
    [z3,h3,c3]=rhs(Z+dt/2*z2,H+dt/2*h2,C+dt/2*c2,A,B,K,G,kappa_all);
    [z4,h4,c4]=rhs(Z+dt*z3,H+dt*h3,C+dt*c3,A,B,K,G,kappa_all);
    Z=Z+dt/6*(z1+2*z2+2*z3+z4);
    H=H+dt/6*(h1+2*h2+2*h3+h4);
    C=C+dt/6*(c1+2*c2+2*c3+c4);
    if any(~isfinite(Z(:))) || any(~isfinite(H(:))) || ...
            any(~isfinite(C)) || any(C<=0)
        error('Invalid numerical solution.');
    end

    % Grid-based event detection. Re-evaluate after simultaneous resets.
    % W includes the leader-edge contributions only at pinned followers.
    triggered_now=false(1,N);
    for pass=1:N
        s=K*(H*G);
        e=H-Z;
        Dcoef=(W*(1+delta*C.^2))';
        Scoef=0.25*(W*(C.*(s'.^2)))';
        threshold=mu*exp(-nu*t(k+1))+rho*sum(e.^2,1);
        f=Dcoef.*(K*e).^2-Scoef-threshold;
        hit=find((f>=0)&(~triggered_now));
        if isempty(hit),break;end
        for j=1:length(hit)
            i=hit(j);
            event_count(i)=event_count(i)+1;
            nLogged=nLogged+1;
            event_log(nLogged,:)=[i,event_count(i),t(k+1)];
            triggered_now(i)=true;
        end
        H(:,hit)=Z(:,hit);
    end
    E_hist(k+1,:)=reshape(Z',1,3*N);
    C_hist(k+1,:)=C';
end
event_log=event_log(1:nLogged,:);
if nLogged~=sum(event_count)
    error('Inconsistent event counts.');
end
if min(min(diff(C_hist))) < -1e-10
    error('Adaptive weights are not nondecreasing.');
end
maxError=max(abs(E_hist),[],2);
outside=find(maxError>tol);
settleTime=NaN;
if isempty(outside)
    settleTime=0;
elseif outside(end)<length(t)
    settleTime=t(outside(end)+1);
end
end

function [dZ,dH,dC]=rhs(Z,H,C,A,B,K,G,kappa_all)
% Squared adaptive coupling in the control law.
% One symmetric weight for each undirected edge, one for each pin.
s=K*(H*G);
U=-(C'.^2.*s)*G';
dZ=A*Z+B*U;
dH=A*H;
dC=kappa_all.*C.*(s'.^2);
end
