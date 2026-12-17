function Comparison_05_Fig18_Topologies(staticMode,dt)
% Fig. 18: average event counts for 4, 6 and 8 leaderless agents.
% Uses the unchanged controller and adaptive law of the original-parameter Fig. 4.
% Default static threshold follows the earlier Fig. 2/3 endpoint-matched benchmark.
% 'initial' and 'average' are alternative, separately labeled benchmark choices.
% Added initial conditions are explicitly documented; no target counts or tuning.
% Initial broadcasts at t=0 are excluded. RK4 and grid-based triggering are used.
if nargin<1
    staticMode='endpoint';
end
if nargin<2
    dt=0.001;
end
Tend=20;
if ~isscalar(dt) || ~isfinite(dt) || dt<=0 || dt>0.001 || abs(round(Tend/dt)*dt-Tend)>1e-10
    error('Use a positive step <=0.001 s that divides 20 s.');
end
clc;
close all;

A=[0 1 0;0 0 1;0 -1 0];
B=[0;0;1];
Q=eye(3);
P=[2.436358826845201 1.967922166573262 1;
   1.967922166573262 3.794564541075101 1.436358826845201;
   1 1.436358826845201 1.967922166573262];
K=B'*P;
Gamma=K'*K;
careResidual=norm(P*A+A'*P-P*B*B'*P+Q,'fro');
if careResidual>1e-10
    error('Riccati residual exceeds tolerance.');
end

X6=[0.42 -0.44 0.92 -0.86 1.23 -0.68;
    1.23 0.56 -0.91 1.25 -0.57 0.12;
    -0.56 0.12 1.23 -0.67 0.91 -0.46];

c0=0.01;
kappa=0.3;
delta=1;
mu=0.05;
nu=0.3;
rho=0.3;
tolerance=0.1;

% The three networks are the previously described Fig. 1 / Fig. 17 configurations.
% The later manuscript containing Fig. 17/18 is unavailable for rechecking.
% X4 uses the first four original initial states.
% For the 8-agent supplementary experiment, reuse original states for agents 7 and 8.
% This deterministic choice is disclosed, not asserted to be the original paper data.
X4=X6(:,1:4);
X8=[X6 X6(:,1:2)];
edge4=[1 2;2 3;3 4];
edge6=[1 2;1 3;1 4;1 6;2 3;3 5;4 6;5 6];
edge8=[1 2;2 3;3 4;4 5;5 6;6 7;7 8;1 8;1 3;5 7];
networks={edge4,edge6,edge8};
initialStates={X4,X6,X8};
sizes=[4 6 8];
labels={'4-agent path','6-agent irregular','8-agent enhanced ring'};

if strcmp(staticMode,'endpoint')
    staticThreshold=mu*exp(-nu*Tend);
elseif strcmp(staticMode,'initial')
    staticThreshold=mu;
elseif strcmp(staticMode,'average')
    staticThreshold=mu*(1-exp(-nu*Tend))/(nu*Tend);
else
    error('staticMode must be endpoint, initial, or average.');
end
prefix=['Fig18_' staticMode '_' num2str(round(dt*1e6)) 'us'];
fprintf('Static threshold: %.12g (%s)\n',staticThreshold,staticMode);
fprintf('Duration: %.6g s; step: %.9g s; tolerance: %.6g\n',Tend,dt,tolerance);

% Columns: static, proposed dynamic. Each network runs both mechanisms
% from the same initial conditions, with identical control parameters.
totals=zeros(3,2);
averages=zeros(3,2);
settling=NaN*ones(3,2);
finalError=zeros(3,2);
meanInterval=NaN*ones(3,2);
minInterval=NaN*ones(3,2);
allResults=cell(3,2);
mechanisms={'Static','Dynamic'};
for q=1:3
    N=sizes(q);
    edges=networks{q};
    X0=initialStates{q};
    M=size(edges,1);
    G=zeros(N,M);
    for j=1:M
        G(edges(j,1),j)=1;
        G(edges(j,2),j)=-1;
    end
    W=abs(G);
    if rank(G)~=N-1
        error('The undirected communication graph is disconnected.');
    end
    for method=1:2
        isDynamic=(method==2);
        [t,X_hist,C_hist,E_hist,event_count,event_times,event_log,maxError, ...
            settleTime,meanIEI,minIEI]=simulate_case(A,B,K,G,W,X0,c0,kappa, ...
            delta,mu,nu,rho,staticThreshold,isDynamic,Tend,dt,tolerance);
        totals(q,method)=sum(event_count);
        averages(q,method)=totals(q,method)/N;
        settling(q,method)=settleTime;
        finalError(q,method)=maxError(end);
        meanInterval(q,method)=meanIEI;
        minInterval(q,method)=minIEI;
        tag=[prefix '_N' num2str(N) '_' mechanisms{method}];
        save([tag '_Result.mat'],'t','X_hist','C_hist','E_hist','event_count', ...
            'event_times','event_log','maxError','settleTime','meanIEI','minIEI', ...
            'A','B','P','Q','K','Gamma','G','W','edges','X0','c0','kappa', ...
            'delta','mu','nu','rho','staticThreshold','staticMode','isDynamic', ...
            'Tend','dt','tolerance');
        write_case_csv(tag,t,X_hist,C_hist,E_hist,event_log,maxError,event_count,edges,N);
        allResults{q,method}=event_count;
        fprintf('%s / %s\n',labels{q},mechanisms{method});
        fprintf('Events per agent: '); fprintf('%d ',event_count); fprintf('\n');
        fprintf('Total=%d; average=%.6f; settling=%.6f s; final error=%.9g\n', ...
            totals(q,method),averages(q,method),settleTime,maxError(end));
    end
end
reduction=NaN*ones(3,1);
for q=1:3
    if totals(q,1)>0
        reduction(q)=100*(totals(q,1)-totals(q,2))/totals(q,1);
    end
end

fid=fopen([prefix '_Summary.csv'],'w');
if fid<0,error('Cannot open summary output.');end
fprintf(fid,['Network,Agents,Edges,StaticTotal,DynamicTotal,StaticMean,DynamicMean,' ...
    'Reduction_pct,StaticSettling_s,DynamicSettling_s,StaticFinalError,DynamicFinalError,' ...
    'StaticMeanIEI_s,DynamicMeanIEI_s,StaticMinIEI_s,DynamicMinIEI_s,StaticThreshold\n']);
for q=1:3
    fprintf(fid,'%s,%d,%d,%d,%d,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g\n', ...
        labels{q},sizes(q),size(networks{q},1),totals(q,1),totals(q,2), ...
        averages(q,1),averages(q,2),reduction(q),settling(q,1),settling(q,2), ...
        finalError(q,1),finalError(q,2),meanInterval(q,1),meanInterval(q,2), ...
        minInterval(q,1),minInterval(q,2),staticThreshold);
    fprintf('%s: reduction = %.4f %%\n',labels{q},reduction(q));
end
fclose(fid);
save([prefix '_Summary.mat'],'sizes','labels','networks','initialStates','totals', ...
    'averages','reduction','settling','finalError','meanInterval','minInterval', ...
    'allResults','staticThreshold','staticMode','Tend','dt','tolerance', ...
    'A','B','P','Q','K','c0','kappa','delta','mu','nu','rho');

% Plot Fig. 18: average events per agent and actual reduction percentage.
% Use ordinary bar calls, integer MarkerSize, and no manually moved subplots.
figure(18);clf;
set(gcf,'Color','w','Position',[100 80 1000 680]);
x=1:3;
xs=x-0.18; xd=x+0.18;
blue=[0 0.4470 0.7410];
orange=[0.8500 0.3250 0.0980];
green=[0.4660 0.6740 0.1880];
yyaxis left;
hold on;
hs=bar(xs,averages(:,1)',0.32);
set(hs,'FaceColor',blue);
hd=bar(xd,averages(:,2)',0.32);
set(hd,'FaceColor',orange);
top=max(averages(:));
if top<=0,top=1;end
ylim([0 1.25*top]);
for q=1:3
    text(xs(q),averages(q,1)+0.025*top,sprintf('%.2f',averages(q,1)), ...
        'HorizontalAlignment','center','FontSize',11);
    text(xd(q),averages(q,2)+0.025*top,sprintf('%.2f',averages(q,2)), ...
        'HorizontalAlignment','center','FontSize',11);
end
ylabel('Average triggering events per agent');
set(gca,'YColor',blue);
yyaxis right;
hold on;
hr=plot(x,reduction','-o','Color',green,'LineWidth',1.5,'MarkerSize',6);
valid=reduction(isfinite(reduction));
if isempty(valid)
    lo=-10;hi=10;
else
    lo=min([0;valid])-10;hi=max([0;valid])+10;
end
ylim([lo hi]);
for q=1:3
    if isfinite(reduction(q))
        text(x(q),reduction(q)+0.035*(hi-lo),sprintf('%.2f%%',reduction(q)), ...
            'HorizontalAlignment','center','Color',green,'FontSize',11);
    end
end
ylabel('Trigger reduction (%)');
set(gca,'YColor',green);
xlim([0.5 3.5]);
set(gca,'XTick',1:3,'XTickLabel',labels,'FontName','Times New Roman','FontSize',12,'LineWidth',1);
xlabel('Network configuration');
legend([hs hd hr],{'Static threshold','Proposed dynamic threshold','Trigger reduction (%)'}, ...
    'Location','northeast');
grid on;box on;hold off;
try
    print(gcf,[prefix '.tif'],'-dtiff','-r600');
catch
    fprintf('TIFF export unavailable; use the Syslab graphics export menu.\n');
end
end

function [t,X_hist,C_hist,E_hist,event_count,event_times,event_log,maxError, ...
    settleTime,meanIEI,minIEI]=simulate_case(A,B,K,G,W,X0,c0,kappa, ...
    delta,mu,nu,rho,staticThreshold,isDynamic,Tend,dt,tolerance)
N=size(X0,2);
M=size(G,2);
nSteps=round(Tend/dt);
t=(0:nSteps)'*dt;
X=X0; H=X0; C=c0*ones(M,1);
X_hist=zeros(nSteps+1,3*N);
C_hist=zeros(nSteps+1,M);
E_hist=zeros(nSteps+1,3*(N-1));
event_count=zeros(1,N);
event_times=zeros(nSteps,N);
event_log=zeros(N*nSteps,3);
nLogged=0;

X_hist(1,:)=reshape(X',1,3*N);
C_hist(1,:)=C';
E_hist(1,:)=reshape((X(:,2:N)-repmat(X(:,1),1,N-1))',1,3*(N-1));

for k=1:nSteps
    % Integrate plant, local state predictors and adaptive edge gains.
    [x1,h1,c1]=rhs(X,H,C,A,B,K,G,kappa);
    [x2,h2,c2]=rhs(X+dt/2*x1,H+dt/2*h1,C+dt/2*c1,A,B,K,G,kappa);
    [x3,h3,c3]=rhs(X+dt/2*x2,H+dt/2*h2,C+dt/2*c2,A,B,K,G,kappa);
    [x4,h4,c4]=rhs(X+dt*x3,H+dt*h3,C+dt*c3,A,B,K,G,kappa);
    X=X+dt/6*(x1+2*x2+2*x3+x4);
    H=H+dt/6*(h1+2*h2+2*h3+h4);
    C=C+dt/6*(c1+2*c2+2*c3+c4);

    if any(~isfinite(X(:))) || any(~isfinite(H(:))) || any(~isfinite(C)) || any(C<=0)
        error('Invalid numerical solution.');
    end

    % Test Eq. (13) and reset only agents whose threshold is crossed.
    % At a grid instant, a reset can change a neighbor's trigger function.
    triggered_now=false(1,N);
    for pass=1:N
        s=K*(H*G);
        e=H-X;
        Dcoef=(W*(1+delta*C.^2))';
        Scoef=0.25*(W*(C.*(s'.^2)))';
        if isDynamic
            y=mu*exp(-nu*t(k+1))+rho*sum(e.^2,1);
        else
            y=staticThreshold*ones(1,N);
        end
        f=Dcoef.*(K*e).^2-Scoef-y;
        hit=find((f>=0)&(~triggered_now));
        if isempty(hit)
            break;
        end
        for j=1:length(hit)
            i=hit(j);
            event_count(i)=event_count(i)+1;
            event_times(event_count(i),i)=t(k+1);
            nLogged=nLogged+1;
            event_log(nLogged,:)=[i,event_count(i),t(k+1)];
            triggered_now(i)=true;
        end
        H(:,hit)=X(:,hit);
    end

    X_hist(k+1,:)=reshape(X',1,3*N);
    C_hist(k+1,:)=C';
    E_hist(k+1,:)=reshape((X(:,2:N)-repmat(X(:,1),1,N-1))',1,3*(N-1));
end
event_log=event_log(1:nLogged,:);

if min(min(diff(C_hist))) < -1e-10
    error('Adaptive edge weights are not nondecreasing.');
end
if nLogged~=sum(event_count)
    error('Inconsistent event statistics.');
end
for i=1:N
    if any(diff(event_times(1:event_count(i),i))<=0)
        error('Duplicate or unordered trigger times.');
    end
end


maxError=max(abs(E_hist),[],2);
outside=find(maxError>tolerance);
settleTime=NaN;
if isempty(outside)
    settleTime=0;
elseif outside(end)<length(t)
    settleTime=t(outside(end)+1);
end
% Inter-event intervals exclude the initial broadcast and terminal interval.
intervalSum=0; intervalCount=0; minIEI=NaN;
for i=1:N
    if event_count(i)>1
        v=diff(event_times(1:event_count(i),i));
        intervalSum=intervalSum+sum(v);
        intervalCount=intervalCount+length(v);
        if isnan(minIEI),minIEI=min(v);else,minIEI=min(minIEI,min(v));end
    end
end
meanIEI=NaN;
if intervalCount>0
    meanIEI=intervalSum/intervalCount;
end
end

function write_case_csv(tag,t,X_hist,C_hist,E_hist,event_log,maxError,event_count,edges,N)
fid=fopen([tag '_Trajectory.csv'],'w');
if fid<0,error('Cannot open trajectory output.');end
fprintf(fid,'Time_s');
for d=1:3
    for i=1:N
        fprintf(fid,',x%d%d',i,d);
    end
end
for d=1:3
    for i=2:N
        fprintf(fid,',x%d%d_minus_x1%d',i,d,d);
    end
end
for j=1:size(edges,1)
    fprintf(fid,',c%d%d',edges(j,1),edges(j,2));
end
fprintf(fid,',MaxAbsError\n');
for k=1:length(t)
    fprintf(fid,'%.9f',t(k));
    fprintf(fid,',%.15g',[X_hist(k,:) E_hist(k,:) C_hist(k,:) maxError(k)]);
    fprintf(fid,'\n');
end
fclose(fid);
fid=fopen([tag '_Events.csv'],'w');
if fid<0,error('Cannot open event output.');end
fprintf(fid,'Agent,Event,Time_s\n');
for k=1:size(event_log,1)
    fprintf(fid,'%d,%d,%.9f\n',event_log(k,1),event_log(k,2),event_log(k,3));
end
fclose(fid);
fid=fopen([tag '_Counts.csv'],'w');
if fid<0,error('Cannot open counts output.');end
fprintf(fid,'Agent,Events\n');
for i=1:N
    fprintf(fid,'%d,%d\n',i,event_count(i));
end
fclose(fid);
end

function [dX,dH,dC]=rhs(X,H,C,A,B,K,G,kappa)
% Eqs. (11)--(12): one positive, symmetric weight per undirected edge.
s=K*(H*G);
U=-(C'.^2.*s)*G';
dX=A*X+B*U;
dH=A*H;
dC=kappa*C.*(s'.^2);
end
