function Comparison_01_Fig12_Fig13_Revised(mode,run_full_scan)
% FIG 12/13: leader-follower comparison of exponential-only and proposed
% error-dependent dynamic thresholds. Actual RK4 integration and events.
% Default: exploratory benchmark (mu_ref=0.0125).
% For a matched-parameter ablation, call this function with 'matched'.
% The exploratory setting is not a prespecified equal-parameter comparison.
% The actual reduction is computed from event logs and is not guaranteed to be 20%.
% 'exploratory': benchmark mu=0.0125, selected after a sensitivity sweep;
% NOT a matched-parameter experiment or a reproduction of references 18/23.
% All proposed parameters and prior Fig 7/8 pinning settings are unchanged.
% No target counts, forced reduction, artificial events or curve fitting.
if nargin<1
    mode='exploratory';
end
if nargin<2
    run_full_scan=false;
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
edges=[1 2;1 3;1 4;1 6;2 3;3 5;4 6;5 6];
pins=[1 3 5];
allEdges=[edges;pins' zeros(3,1)];
G=zeros(N,11);
for j=1:8
    G(edges(j,1),j)=1;
    G(edges(j,2),j)=-1;
end
for j=1:3
    G(pins(j),8+j)=1;
end
W=abs(G);
Wf=W(:,1:8);
Ag=Wf*Wf'-diag(sum(Wf,2));
Theta=diag([1 0 1 0 1 0]);

X0=[0.42 -0.44 0.92 -0.86 1.23 -0.68;
    1.23 0.57 -0.91 1.24 -0.57 0.12;
    -0.57 0.12 1.23 -0.67 0.91 -0.46];
x0_initial=[0.5;0.3;0.1];
Z0=X0-repmat(x0_initial,1,N);
c0=0.01;
kappa=0.3;
% Retain the previously disclosed Fig 7/8 candidate leader-edge parameters.
pin_initial=[0.21;0.11;0.17];
pin_kappa=[1.58;0.27;0.89];
C_init=[c0*ones(8,1);pin_initial];
kap=[kappa*ones(8,1);pin_kappa];
delta=1;
mu=0.05;
nu=0.3;
rho=0.3;
Tend=20;
dt=0.001;
tolerance=0.1;

% Primary comparison isolates the squared measurement-error term.
% The alternate case is an exploratory change of the benchmark ONLY.
if strcmp(mode,'matched')
    mu_ref=mu;
    nu_ref=nu;
    ref_label='Exponential-only (matched)';
elseif strcmp(mode,'exploratory')
    mu_ref=0.0125;
    nu_ref=nu;
    ref_label='Exponential-only (exploratory)';
else
    error('mode must be matched or exploratory.');
end
prefix=['Fig12_Fig13_Revised_' mode];
fprintf('\nRunning comparison mode: %s\n',mode);
fprintf('Reference: mu=%.6g, nu=%.6g, rho=0\n',mu_ref,nu_ref);
fprintf('Proposed: mu=%.6g, nu=%.6g, rho=%.6g\n',mu,nu,rho);
fprintf('Counts and reduction will be calculated from actual events.\n');


[t,events_ref,count_ref,E_ref,C_ref,maxError_ref,settle_ref]= ...
    simulate_case(A,B,K,G,W,Z0,C_init,kap,delta,mu_ref,nu_ref,0,Tend,dt,tolerance);
[tp,events_pro,count_pro,E_pro,C_pro,maxError_pro,settle_pro]= ...
    simulate_case(A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho,Tend,dt,tolerance);
if any(t~=tp)
    error('Time grid mismatch.');
end

total_ref=sum(count_ref);
total_pro=sum(count_pro);
reduction_pct=NaN*ones(1,N);
for i=1:N
    if count_ref(i)>0
        reduction_pct(i)=100*(count_ref(i)-count_pro(i))/count_ref(i);
    end
end
total_reduction=NaN;
if total_ref>0
    total_reduction=100*(total_ref-total_pro)/total_ref;
end
leader_hist=[x0_initial(1)+sin(t)*x0_initial(2)+(1-cos(t))*x0_initial(3), ...
             cos(t)*x0_initial(2)+sin(t)*x0_initial(3), ...
             -sin(t)*x0_initial(2)+cos(t)*x0_initial(3)];
leader_expanded=[repmat(leader_hist(:,1),1,N) repmat(leader_hist(:,2),1,N) repmat(leader_hist(:,3),1,N)];
X_ref=E_ref+leader_expanded;
X_pro=E_pro+leader_expanded;

fprintf('\nMode: %s\n',mode);
fprintf('Reference mu=%g, nu=%g, rho=0\n',mu_ref,nu_ref);
fprintf('Proposed mu=%g, nu=%g, rho=%g\n',mu,nu,rho);
fprintf('Follower  Reference  Proposed  Reduction(%%)\n');
for i=1:N
    fprintf('%d %10d %10d %12.4f\n',i,count_ref(i),count_pro(i),reduction_pct(i));
end
fprintf('Total reference=%d, proposed=%d, reduction=%.6f %%\n',total_ref,total_pro,total_reduction);
fprintf('Settling (tol %.3f): %.6f / %.6f s\n',tolerance,settle_ref,settle_pro);
fprintf('Final max error: %.12g / %.12g\n',maxError_ref(end),maxError_pro(end));

save([prefix '_Result.mat'],'t','A','B','Q','P','K','Gamma','edges','pins','allEdges', ...
    'G','W','Ag','Theta','X0','Z0','x0_initial','leader_hist','c0','kappa','pin_initial','pin_kappa', ...
    'C_init','kap','delta','mu','nu','rho','mu_ref','nu_ref','Tend','dt','tolerance','mode', ...
    'events_ref','events_pro','count_ref','count_pro','total_ref','total_pro','reduction_pct', ...
    'total_reduction','E_ref','E_pro','C_ref','C_pro','X_ref','X_pro', ...
    'maxError_ref','maxError_pro','settle_ref','settle_pro');

write_events([prefix '_Events.csv'],events_ref,count_ref,events_pro,count_pro);
write_trajectory([prefix '_Reference_Trajectory.csv'],t,X_ref,E_ref,C_ref,maxError_ref,allEdges);
write_trajectory([prefix '_Proposed_Trajectory.csv'],t,X_pro,E_pro,C_pro,maxError_pro,allEdges);
fid=fopen([prefix '_Counts.csv'],'w');
if fid<0
    error('Cannot open count output file.');
end
fprintf(fid,'Follower,Exponential_only,Proposed,Reduction_pct\n');
for i=1:N
    fprintf(fid,'%d,%d,%d,%.15g\n',i,count_ref(i),count_pro(i),reduction_pct(i));
end
fprintf(fid,'Total,%d,%d,%.15g\n',total_ref,total_pro,total_reduction);
fclose(fid);

% Full sensitivity study retains all 48 cases, including negative savings.
if run_full_scan
    write_scan(A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho,Tend,dt,tolerance);
end

figure(12);clf;
set(gcf,'Color','w','Position',[90 70 1300 560]);
hold on;
for i=1:N
    tr=events_ref(1:count_ref(i),i);
    ts=events_pro(1:count_pro(i),i);
    hr=plot(tr,(i-0.06)*ones(size(tr)),'r.','MarkerSize',3);
    hp=plot(ts,(i+0.11)*ones(size(ts)),'b.','MarkerSize',3);
    if i==1
        hR=hr;hP=hp;
    end
end
xlim([0 Tend]);ylim([0.5 N+0.6]);
set(gca,'XTick',0:2:Tend,'YTick',1:N,'YTickLabel', ...
    {'Follower 1','Follower 2','Follower 3','Follower 4','Follower 5','Follower 6'});
set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1);
xlabel('t/s');ylabel('Follower index');
legend([hR hP],{ref_label,'Proposed dynamic threshold'},'Location','northeast');
grid on;box on;hold off;
try
    print(gcf,['Fig12_Revised_' mode '.tif'],'-dtiff','-r600');
catch
    fprintf('Fig 12 TIFF export unavailable; use the graphics export menu.\n');
end

figure(13);clf;
set(gcf,'Color','w','Position',[160 100 920 620]);
x=1:N;xr=x-0.18;xp=x+0.18;
blue=[0 0.4470 0.7410];orange=[0.8500 0.3250 0.0980];green=[0.4660 0.6740 0.1880];
yyaxis left;
hold on;
br=bar(xr,count_ref,0.32);
bp=bar(xp,count_pro,0.32);
set(br,'FaceColor',blue,'EdgeColor',[0 0 0]);
set(bp,'FaceColor',orange,'EdgeColor',[0 0 0]);
leftMax=max(10,10*ceil(1.3*max([count_ref count_pro])/10));
xlim([0.5 N+0.5]);ylim([0 leftMax]);
set(gca,'XTick',1:N,'FontName','Times New Roman','FontSize',12,'LineWidth',1);
xlabel('Follower Index');ylabel('Number of triggers');
for i=1:N
    text(xr(i),count_ref(i)+0.018*leftMax,sprintf('%d',count_ref(i)),'HorizontalAlignment','center');
    text(xp(i),count_pro(i)+0.018*leftMax,sprintf('%d',count_pro(i)),'HorizontalAlignment','center');
end
grid on;box on;
yyaxis right;
hold on;
hl=plot(x,reduction_pct,'-o','Color',green,'LineWidth',1.8);
validR=reduction_pct(~isnan(reduction_pct));
if isempty(validR)
    lo=-10;hi=10;
else
    lo=min(-5,10*floor(min(validR)/10)-5);
    hi=max(5,10*ceil(max(validR)/10)+5);
end
ylim([lo hi]);ylabel('Trigger Reduction Rate (%)');
set(gca,'YColor',green);
for i=1:N
    if ~isnan(reduction_pct(i))
        text(x(i),reduction_pct(i)+0.02*(hi-lo),sprintf('%.2f%%',reduction_pct(i)), ...
            'HorizontalAlignment','center','Color',green);
    end
end
legend([br bp hl],{ref_label,'Proposed dynamic threshold','Trigger reduction (%)'},'Location','northeast');
hold off;
try
    print(gcf,['Fig13_Revised_' mode '.tif'],'-dtiff','-r600');
catch
    fprintf('Fig 13 TIFF export unavailable; use the graphics export menu.\n');
end
end

function [t,event_times,count,E_hist,C_hist,maxError,settleTime]= ...
    simulate_case(A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho,Tend,dt,tolerance)
N=size(Z0,2);
M=length(C_init);
nSteps=round(Tend/dt);
t=(0:nSteps)'*dt;
Z=Z0;H=Z0;C=C_init;
count=zeros(1,N);
event_times=zeros(nSteps,N);
E_hist=zeros(nSteps+1,3*N);
C_hist=zeros(nSteps+1,M);
E_hist(1,:)=reshape(Z',1,3*N);
C_hist(1,:)=C';
for k=1:nSteps
    [z1,h1,c1]=rhs(Z,H,C,A,B,K,G,kap);
    [z2,h2,c2]=rhs(Z+dt/2*z1,H+dt/2*h1,C+dt/2*c1,A,B,K,G,kap);
    [z3,h3,c3]=rhs(Z+dt/2*z2,H+dt/2*h2,C+dt/2*c2,A,B,K,G,kap);
    [z4,h4,c4]=rhs(Z+dt*z3,H+dt*h3,C+dt*c3,A,B,K,G,kap);
    Z=Z+dt/6*(z1+2*z2+2*z3+z4);
    H=H+dt/6*(h1+2*h2+2*h3+h4);
    C=C+dt/6*(c1+2*c2+2*c3+c4);
    if any(~isfinite(Z(:))) || any(~isfinite(H(:))) || any(~isfinite(C)) || any(C<=0)
        error('Invalid numerical state or adaptive gain.');
    end
    % Grid-based detection approximates continuous-time event triggering.
    % Each follower can broadcast at most once at a given grid instant;
    % reset predictors and reevaluate neighboring trigger conditions.
    triggered_now=false(1,N);
    currentTime=t(k+1);
    for pass=1:N
        s=K*(H*G);
        Dcoef=(W*(1+delta*C.^2))';
        Scoef=0.25*(W*(C.*(s'.^2)))';
        e=H-Z;
        y=mu*exp(-nu*currentTime)+rho*sum(e.^2,1);
        f=Dcoef.*(K*e).^2-Scoef-y;
        triggered=find((f>=0)&(~triggered_now));
        if isempty(triggered)
            break;
        end
        for j=1:length(triggered)
            i=triggered(j);
            count(i)=count(i)+1;
            event_times(count(i),i)=currentTime;
            triggered_now(i)=true;
        end
        H(:,triggered)=Z(:,triggered);
    end
    E_hist(k+1,:)=reshape(Z',1,3*N);
    C_hist(k+1,:)=C';
end
if min(min(diff(C_hist))) < -1e-10
    error('Nonmonotone adaptive coupling gain.');
end
for i=1:N
    if count(i)>1 && any(diff(event_times(1:count(i),i))<=0)
        error('Repeated or unordered event times.');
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
end

function [dZ,dH,dC]=rhs(Z,H,C,A,B,K,G,kap)
% Z=x_i-x_0, H=xhat_i-x_0; pinned leader has zero relative state.
s=K*(H*G);
U=-(C'.^2.*s)*G';
dZ=A*Z+B*U;
dH=A*H;
dC=kap.*C.*(s'.^2);
end

function write_events(filename,tr,nr,tp,np)
fid=fopen(filename,'w');
if fid<0
    error('Cannot open event log.');
end
fprintf(fid,'Mechanism,Follower,Event,Time_s\n');
for i=1:length(nr)
    for j=1:nr(i)
        fprintf(fid,'Exponential_only,%d,%d,%.6f\n',i,j,tr(j,i));
    end
    for j=1:np(i)
        fprintf(fid,'Proposed,%d,%d,%.6f\n',i,j,tp(j,i));
    end
end
fclose(fid);
end

function write_trajectory(filename,t,X,E,C,maxError,allEdges)
fid=fopen(filename,'w');
if fid<0
    error('Cannot open trajectory output.');
end
N=size(X,2)/3;
fprintf(fid,'Time_s');
for d=1:3
    for i=1:N
        fprintf(fid,',x%d%d',i,d);
    end
end
for d=1:3
    for i=1:N
        fprintf(fid,',x%d%d_minus_x0%d',i,d,d);
    end
end
for j=1:size(allEdges,1)
    fprintf(fid,',c%d%d',allEdges(j,1),allEdges(j,2));
end
fprintf(fid,',MaxAbsError\n');
for k=1:length(t)
    fprintf(fid,'%.6f',t(k));
    row=[X(k,:) E(k,:) C(k,:) maxError(k)];
    for j=1:length(row)
        fprintf(fid,',%.15g',row(j));
    end
    fprintf(fid,'\n');
end
fclose(fid);
end

function write_scan(A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho,Tend,dt,tolerance)
% Exploratory benchmark-only sensitivity. Proposed settings never change.
% Common evaluation criteria, not new manuscript parameters:
% settling <=10 s; final error <=0.01; max error on [15,20] s <=0.02.
mus=mu*[0.25 0.5 1 2];
nus=nu*[0.5 1 1.5 2];
steps=[dt dt/2 dt/4];
fid=fopen('Fig12_Fig13_Native_Sensitivity.csv','w');
if fid<0
    error('Cannot open sensitivity output.');
end
fprintf(fid,['Step_s,Reference_mu,Reference_nu,Reference_events,Proposed_events,Reduction_pct,' ...
    'Reference_settling_s,Proposed_settling_s,Reference_final_error,Proposed_final_error,' ...
    'Reference_tail_max,Proposed_tail_max,Reference_ISE,Proposed_ISE,Reference_pass,Proposed_pass\n']);
for q=1:length(steps)
    ds=steps(q);
    [t,~,np,ep,~,errp,sp]=simulate_case(A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho,Tend,ds,tolerance);
    id=round(15/ds)+1;
    tailp=max(errp(id:end));isep=ds*sum(sum(ep(2:end,:).^2));
    goodp=(sp<=10)&&(errp(end)<=0.01)&&(tailp<=0.02);
    for a=1:length(mus)
        for b=1:length(nus)
            [tr,~,nr,er,~,errr,sr]=simulate_case(A,B,K,G,W,Z0,C_init,kap,delta,mus(a),nus(b),0,Tend,ds,tolerance);
            tailr=max(errr(id:end));iser=ds*sum(sum(er(2:end,:).^2));
            goodr=(sr<=10)&&(errr(end)<=0.01)&&(tailr<=0.02);
            reduction=NaN;
            if sum(nr)>0
                reduction=100*(sum(nr)-sum(np))/sum(nr);
            end
            fprintf(fid,['%.9g,%.12g,%.12g,%d,%d,%.12g,%.9g,%.9g,%.12g,%.12g,' ...
                '%.12g,%.12g,%.12g,%.12g,%d,%d\n'],ds,mus(a),nus(b),sum(nr),sum(np), ...
                reduction,sr,sp,errr(end),errp(end),tailr,tailp,iser,isep,goodr,goodp);
        end
    end
end
fclose(fid);
end
