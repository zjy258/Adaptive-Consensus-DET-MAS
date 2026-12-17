function Sensitivity_01_Fig19(dt)
% Fig. 19: one-factor-at-a-time parameter sensitivity, leaderless case.
% Identical dynamics, RK4 and trigger/reset solver to Fig. 18.
% All six agents use the same value of the scanned parameter.
% Initial broadcasts are excluded from event counts.
% Default step and horizon match Fig. 18 (0.001 s, 20 s).
% Grid points are explicit; no fitted or synthetic count curves.
if nargin<1
    dt=0.001;
end
Tend=20;
if ~isscalar(dt) || ~isfinite(dt) || dt<=0 || dt>0.001 || abs(round(Tend/dt)*dt-Tend)>1e-10
    error('Use a positive step <=0.001 s that divides 20 s.');
end
clc;
close all;
N=6;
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

X0=[0.42 -0.44 0.92 -0.86 1.23 -0.68;
    1.23 0.56 -0.91 1.25 -0.57 0.12;
    -0.56 0.12 1.23 -0.67 0.91 -0.46];

c0=0.01;
kappa=0.3;
delta=1;
mu=0.05;
nu=0.3;
rho=0.3;
tolerance=0.1;


edges=[1 2;1 3;1 4;1 6;2 3;3 5;4 6;5 6];
M=size(edges,1);
G=zeros(N,M);
for j=1:M
    G(edges(j,1),j)=1;
    G(edges(j,2),j)=-1;
end
W=abs(G);
base=[rho mu nu delta];
names={'rho','mu','nu','delta'};
labels={'ρ','μ','ν','δ'};
panelLabels={'(a)','(b)','(c)','(d)'};
grids={(1:50)*0.02,(1:50)*0.002,(1:45)*0.02,(1:50)*0.05};
prefix=['Fig19_' num2str(round(dt*1e6)) 'us'];
nCases=0;
for q=1:4
    nCases=nCases+length(grids{q});
end
% Columns: parameter index, value, rho, mu, nu, delta, total, mean,
% settling time, final error, mean IEI, minimum IEI, reached, agent counts.
results=NaN*ones(nCases,13+N);
baselineRows=zeros(1,4);
row=0;
fid=fopen([prefix '_Sensitivity_Data.csv'],'w');
if fid<0,error('Cannot open sensitivity data output.');end
fprintf(fid,['Parameter,Value,Rho,Mu,Nu,Delta,TotalEvents,MeanEvents,' ...
    'SettlingTime_s,FinalMaxError,MeanIEI_s,MinIEI_s,ReachedTolerance']);
for i=1:N,fprintf(fid,',Agent%dEvents',i);end
fprintf(fid,'\n');
fie=fopen([prefix '_Event_Log.csv'],'w');
if fie<0
    fclose(fid);
    error('Cannot open event log output.');
end
fprintf(fie,'Parameter,Value,Agent,Event,Time_s\n');
fprintf('Fig. 19: %d cases, T=%.6g s, dt=%.9g s.\n',nCases,Tend,dt);

for q=1:4
    v=grids{q};
    for j=1:length(v)
        row=row+1;
        pars=base;
        % Decimal rounding makes the intended baseline values identical.
        pars(q)=round(v(j)*1e12)/1e12;
        rhoTest=pars(1);muTest=pars(2);nuTest=pars(3);deltaTest=pars(4);
        [t,X_hist,C_hist,E_hist,event_count,event_times,event_log,maxError, ...
            settleTime,meanIEI,minIEI]=simulate_case(A,B,K,G,W,X0,c0,kappa, ...
            deltaTest,muTest,nuTest,rhoTest,0,true,Tend,dt,tolerance);
        total=sum(event_count);
        average=total/N;
        reached=isfinite(settleTime);
        results(row,:)=[q pars(q) pars total average settleTime maxError(end) ...
            meanIEI minIEI reached event_count];
        fprintf(fid,'%s',names{q});
        fprintf(fid,',%.15g',results(row,2:end));
        fprintf(fid,'\n');
        for k=1:size(event_log,1)
            fprintf(fie,'%s,%.12g,%d,%d,%.9f\n',names{q},pars(q), ...
                event_log(k,1),event_log(k,2),event_log(k,3));
        end
        if abs(pars(q)-base(q))<1e-12
            baselineRows(q)=row;
            if q==1
                save([prefix '_Baseline_Result.mat'],'t','X_hist','C_hist','E_hist', ...
                    'event_count','event_times','event_log','maxError','settleTime', ...
                    'A','B','P','Q','K','Gamma','G','W','edges','X0','c0','kappa', ...
                    'rho','mu','nu','delta','Tend','dt','tolerance');
            end
        end
        fprintf('%s=%.6g: total=%d, mean=%.4f, settling=%.6f s, final error=%.9g\n', ...
            names{q},pars(q),total,average,settleTime,maxError(end));
    end
end
fclose(fid);
fclose(fie);
if any(baselineRows==0)
    error('Missing baseline sample in a parameter sweep.');
end
for q=2:4
    if any(results(baselineRows(q),7:end)~=results(baselineRows(1),7:end))
        % NaN settling or interval results may also trigger this warning.
        fprintf('WARNING: check repeated baseline results in the CSV output.\n');
    end
end
fprintf('Baseline total events: %d\n',results(baselineRows(1),7));
fprintf('Baseline mean events: %.6f\n',results(baselineRows(1),8));
fprintf('Baseline settling time: %.6f s\n',results(baselineRows(1),9));
save([prefix '_Sensitivity_Data.mat'],'results','baselineRows','base','names','grids', ...
    'A','B','Q','P','K','Gamma','G','W','edges','X0','c0','kappa','Tend','dt','tolerance');

% Plain 2-by-2 subplot layout; no manual Position changes and no yyaxis.
% The open circle shows the actual baseline sample, not an imposed minimum.
% Red crosses, if any, show cases not satisfying the finite-horizon tolerance.
figure(19);clf;
set(gcf,'Color','w','Position',[80 70 1050 780]);
for q=1:4
    subplot(2,2,q);hold on;
    ix=find(results(:,1)==q);
    plot(results(ix,2),results(ix,8),'b-','LineWidth',1.3);
    b=baselineRows(q);
    plot(results(b,2),results(b,8),'bo','MarkerSize',6,'LineWidth',1.1);
    fail=ix(results(ix,13)==0);
    if ~isempty(fail)
        plot(results(fail,2),results(fail,8),'rx','MarkerSize',5,'LineWidth',1);
    end
    title(panelLabels{q});
    xlabel(labels{q});
    ylabel('Average trigger count');
    xlim([0 max(grids{q})]);
    set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1);
    box on;grid on;hold off;
    eligible=ix(results(ix,13)==1);
    if ~isempty(eligible)
        [bestMean,j]=min(results(eligible,8));
        r=eligible(j);
        fprintf('%s: minimum mean among converged grid samples %.6f at %.6g; settling %.6f s.\n', ...
            names{q},bestMean,results(r,2),results(r,9));
    else
        fprintf('%s: no sample attained the finite-horizon tolerance.\n',names{q});
    end
end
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

function [dX,dH,dC]=rhs(X,H,C,A,B,K,G,kappa)
% Eqs. (11)--(12): one positive, symmetric weight per undirected edge.
s=K*(H*G);
U=-(C'.^2.*s)*G';
dX=A*X+B*U;
dH=A*H;
dC=kappa*C.*(s'.^2);
end
