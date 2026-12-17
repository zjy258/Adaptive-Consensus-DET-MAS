function Leaderless_02_Fig4_Parameter_Preserved(method,dt)
% Fig 4: numerical recomputation of the leaderless experiment.
% The manuscript's model, controller, parameters and topology are fixed.
% Default: grid-based RK4, matching the Fig 2/3 numerical convention.
% Optional: 'localized' uses exact prediction and event-time bisection.
% dt=0.001 is the manuscript step. Smaller dt is for precision checks only.
% Six-second settling is assessed, never imposed on the solution.

if nargin<1
    method='grid';
end
if nargin<2
    dt=0.001;
end
if ~strcmp(method,'grid') && ~strcmp(method,'localized')
    error('method must be grid or localized.');
end
if dt<=0 || dt>0.001 || abs(round(20/dt)*dt-20)>1e-10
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
X0=[0.42 -0.44 0.92 -0.86 1.23 -0.68;
    1.23 0.56 -0.91 1.25 -0.57 0.12;
    -0.56 0.12 1.23 -0.67 0.91 -0.46];
edges=[1 2;1 3;1 4;1 6;2 3;3 5;4 6;5 6];
M=size(edges,1);
G=zeros(N,M);
for p=1:M
    G(edges(p,1),p)=1;
    G(edges(p,2),p)=-1;
end
W=abs(G);
Ag=W*W'-diag(sum(W,2));

c0=0.01;
kappa=0.3;
delta=1;
mu=0.05;
nu=0.3;
rho=0.3;
Tend=20;
% Evaluation criteria only; they do not enter the controller.
tolerance=0.1;
targetTime=6;

X=X0; H=X0; C=c0*ones(M,1);
nSteps=round(Tend/dt);
t=(0:nSteps)'*dt;
X_hist=zeros(nSteps+1,3*N);
C_hist=zeros(nSteps+1,M);
E1=zeros(nSteps+1,N-1);
E2=E1; E3=E1;
event_count=zeros(1,N);
event_log=zeros(0,3);
X_hist(1,:)=reshape(X',1,3*N);
C_hist(1,:)=C';
E1(1,:)=X(1,2:N)-X(1,1);
E2(1,:)=X(2,2:N)-X(2,1);
E3(1,:)=X(3,2:N)-X(3,1);
localized=strcmp(method,'localized');

for k=1:nSteps
    currentTime=t(k);
    endTime=t(k+1);
    substeps=0;
    while endTime-currentTime>1e-13
        substeps=substeps+1;
        if substeps>100
            error('Too many event substeps in one interval.');
        end
        remaining=endTime-currentTime;
        [Xn,Hn,Cn]=advance(X,H,C,remaining,A,B,K,G,kappa,localized);
        if localized && max(trigger(Xn,Hn,Cn,endTime,K,G,W,delta,mu,nu,rho))>=0
            lo=0; hi=remaining;
            for j=1:30
                if hi-lo<=1e-10
                    break;
                end
                mid=(lo+hi)/2;
                [Xm,Hm,Cm]=advance(X,H,C,mid,A,B,K,G,kappa,localized);
                if max(trigger(Xm,Hm,Cm,currentTime+mid,K,G,W,delta,mu,nu,rho))>=0
                    hi=mid;
                else
                    lo=mid;
                end
            end
            [X,H,C]=advance(X,H,C,hi,A,B,K,G,kappa,localized);
            currentTime=currentTime+hi;
        else
            X=Xn; H=Hn; C=Cn;
            currentTime=endTime;
        end
        if any(~isfinite(X(:))) || any(~isfinite(H(:))) || any(~isfinite(C)) || any(C<=0)
            error('Invalid numerical solution.');
        end
        % Reevaluate neighboring trigger functions after same-time resets.
        done=false(1,N);
        for pass=1:N
            f=trigger(X,H,C,currentTime,K,G,W,delta,mu,nu,rho);
            hit=find((f>=0)&(~done));
            if isempty(hit)
                break;
            end
            for j=1:length(hit)
                i=hit(j);
                event_count(i)=event_count(i)+1;
                event_log(end+1,:)=[i,event_count(i),currentTime];
                done(i)=true;
            end
            H(:,hit)=X(:,hit);
        end
    end
    X_hist(k+1,:)=reshape(X',1,3*N);
    C_hist(k+1,:)=C';
    E1(k+1,:)=X(1,2:N)-X(1,1);
    E2(k+1,:)=X(2,2:N)-X(2,1);
    E3(k+1,:)=X(3,2:N)-X(3,1);
end

if min(min(diff(C_hist))) < -1e-10
    error('Adaptive gains must be nondecreasing.');
end
if size(event_log,1)~=sum(event_count)
    error('Event count mismatch.');
end
for i=1:N
    times=event_log(event_log(:,1)==i,3);
    if any(diff(times)<=0)
        error('Repeated or unordered event times.');
    end
end
Eall=[E1 E2 E3];
maxError=max(abs(Eall),[],2);
bad=find(maxError>tolerance);
settleTime=NaN;
if isempty(bad)
    settleTime=0;
elseif bad(end)<length(t)
    settleTime=t(bad(end)+1);
end
idx6=find(t>=targetTime-1e-10,1);
maxErrorAfter6=max(maxError(idx6:end));
reached6s=maxErrorAfter6<=tolerance;
fprintf('\nMethod: %s; dt=%g s\n',method,dt);
fprintf('Settling time (tolerance %.2f): %.6f s\n',tolerance,settleTime);
fprintf('Maximum error at 6 s: %.9f\n',maxError(idx6));
fprintf('Maximum error over 6--20 s: %.9f\n',maxErrorAfter6);
fprintf('Maximum error at 20 s: %.9f\n',maxError(end));
fprintf('Total events: %d\n',sum(event_count));
disp(event_count);
if reached6s
    fprintf('6-second criterion: PASS\n');
else
    fprintf('6-second criterion: NOT REACHED\n');
end

prefix=sprintf('Fig4_%s_%dus',method,round(dt*1e6));
save([prefix '_Result.mat'],'t','X_hist','E1','E2','E3','C_hist', ...
    'event_count','event_log','maxError','settleTime','maxErrorAfter6','reached6s', ...
    'A','B','Q','P','K','Gamma','X0','edges','G','Ag','c0','kappa', ...
    'delta','mu','nu','rho','Tend','dt','method','targetTime','tolerance');

fid=fopen([prefix '_Trajectory.csv'],'w');
if fid<0
    error('Cannot open trajectory output.');
end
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
for p=1:M
    fprintf(fid,',c%d%d',edges(p,1),edges(p,2));
end
fprintf(fid,',MaxAbsError\n');
for k=1:length(t)
    fprintf(fid,'%.9f',t(k));
    row=[X_hist(k,:) Eall(k,:) C_hist(k,:) maxError(k)];
    fprintf(fid,',%.15g',row);
    fprintf(fid,'\n');
end
fclose(fid);
fid=fopen([prefix '_Events.csv'],'w');
if fid<0
    error('Cannot open event output.');
end
fprintf(fid,'Agent,Event,Time_s\n');
for j=1:size(event_log,1)
    fprintf(fid,'%d,%d,%.12f\n',event_log(j,1),event_log(j,2),event_log(j,3));
end
fclose(fid);

% Plot only computed errors. No smoothing, fitting, or forced zeroing.
figure(4); clf;
set(gcf,'Color','w','Position',[100 50 1180 850]);
colors=[0 0 1;1 0 0;1 0 1;0 0.6 0;0 0 0];
E={E1,E2,E3};
subs={'₀','₁','₂','₃','₄','₅','₆'};
for d=1:3
    subplot(3,1,d);
    hold on;
    labels=cell(1,N-1);
    Ed=E{d};
    for i=2:N
        plot(t,Ed(:,i-1),'Color',colors(i-1,:),'LineWidth',1.1);
        labels{i-1}=['x' subs{i+1} subs{d+1} ' - x₁' subs{d+1}];
    end
    xlim([0 Tend]);
    set(gca,'XTick',0:2.5:Tend,'FontName','Times New Roman','FontSize',11,'LineWidth',1);
    ylabel(['xᵢ' subs{d+1} '(t) - x₁' subs{d+1} '(t)']);
    legend(labels,'Location','northeast');
    grid on; box on;
    if d==3
        xlabel('t/s');
    end
    hold off;
end
try
    print(gcf,[prefix '.tif'],'-dtiff','-r600');
catch
    fprintf('TIFF export unavailable; use the graphics interface.\n');
end
end

function [dx,dh,dc]=rhs(x,h,c,A,B,K,G,kappa)
s=K*(h*G);
u=-(c'.^2.*s)*G';
dx=A*x+B*u;
dh=A*h;
dc=kappa*c.*(s'.^2);
end

function hnew=flow(h,d)
s=sin(d);c=cos(d);
hnew=[1 s 1-c;0 c s;0 -s c]*h;
end

function [xn,hn,cn]=advance(x,h,c,d,A,B,K,G,kappa,localized)
[x1,h1,c1]=rhs(x,h,c,A,B,K,G,kappa);
if localized
    hh=flow(h,d/2);
    hn=flow(h,d);
    [x2,~,c2]=rhs(x+d/2*x1,hh,c+d/2*c1,A,B,K,G,kappa);
    [x3,~,c3]=rhs(x+d/2*x2,hh,c+d/2*c2,A,B,K,G,kappa);
    [x4,~,c4]=rhs(x+d*x3,hn,c+d*c3,A,B,K,G,kappa);
else
    [x2,h2,c2]=rhs(x+d/2*x1,h+d/2*h1,c+d/2*c1,A,B,K,G,kappa);
    [x3,h3,c3]=rhs(x+d/2*x2,h+d/2*h2,c+d/2*c2,A,B,K,G,kappa);
    [x4,h4,c4]=rhs(x+d*x3,h+d*h3,c+d*c3,A,B,K,G,kappa);
    hn=h+d/6*(h1+2*h2+2*h3+h4);
end
xn=x+d/6*(x1+2*x2+2*x3+x4);
cn=c+d/6*(c1+2*c2+2*c3+c4);
end

function f=trigger(x,h,c,t,K,G,W,delta,mu,nu,rho)
s=K*(h*G);e=h-x;
D=(W*(1+delta*c.^2))';
S=0.25*(W*(c.*(s'.^2)))';
f=D.*(K*e).^2-S-mu*exp(-nu*t)-rho*sum(e.^2,1);
end
