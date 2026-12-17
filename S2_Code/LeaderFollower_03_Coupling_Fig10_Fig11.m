function LeaderFollower_03_Coupling_Fig10_Fig11(mode,sourceFile)
if nargin<1
    mode='reference';
end
clc;
close all;
if strcmp(mode,'fromcsv')
    if nargin<2
        error('Supply the actual dynamic trajectory CSV file.');
    end
    [t,C_hist]=read_coupling_csv(sourceFile);
    prefix='Fig10_Fig11_Imported';
    fprintf('Using saved adaptive weights from: %s\n',sourceFile);
else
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

X0=[0.42 -0.44 0.92 -0.86 1.23 -0.68;
    1.23 0.57 -0.91 1.24 -0.57 0.12;
    -0.57 0.12 1.23 -0.67 0.91 -0.46];
x0_initial=[0.5;0.3;0.1];
Z0=X0-repmat(x0_initial,1,N);
c0=0.01;
kappa=0.3;
pin_initial=[0.21;0.11;0.17];
pin_kappa=[1.58;0.27;0.89];
if strcmp(mode,'tuned7s')
    pin_initial=[0.330477;0.168628;0.132279];
    pin_kappa=[1.83024;0.210417;0.981923];
elseif strcmp(mode,'uniform')
    pin_initial=c0*ones(3,1);
    pin_kappa=kappa*ones(3,1);
elseif ~strcmp(mode,'reference')
    error('Use reference, tuned7s, uniform, or fromcsv.');
end
C_init=[c0*ones(8,1);pin_initial];
kap=[kappa*ones(8,1);pin_kappa];
delta=1;
mu=0.05;
nu=0.3;
rho=0.3;
Tend=20;
dt=0.001;
tolerance=0.1;

    [t,event_times,count,E_hist,C_hist,maxError,settleTime]= ...
        simulate_case(A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho,Tend,dt,tolerance);
    prefix=['Fig10_Fig11_' mode];
    fprintf('Configuration: %s\n',mode);
    for i=1:N
        fprintf('Follower %d: %d dynamic events\n',i,count(i));
    end
    fprintf('Total dynamic events: %d\n',sum(count));
    if isfinite(settleTime)
        fprintf('Settling time (tolerance %.3g): %.6f s\n',tolerance,settleTime);
    else
        fprintf('Settling criterion not attained within the simulation.\n');
    end
    save([prefix '_Result.mat'],'t','C_hist','E_hist','maxError','settleTime', ...
        'event_times','count','A','B','Q','P','K','Gamma','edges','pins', ...
        'allEdges','X0','x0_initial','G','W','C_init','kap','delta','mu', ...
        'nu','rho','Tend','dt','tolerance','mode','c0','kappa','pin_initial','pin_kappa');
    fid=fopen([prefix '_Events.csv'],'w');
    if fid<0,error('Cannot open event output.');end
    fprintf(fid,'Follower,Event,Time_s\n');
    for i=1:N
        for j=1:count(i)
            fprintf(fid,'%d,%d,%.9g\n',i,j,event_times(j,i));
        end
    end
    fclose(fid);
end

names={'c12','c13','c14','c16','c23','c35','c46','c56','c10','c30','c50'};
if any(~isfinite(C_hist(:))) || any(C_hist(:)<=0)
    error('Invalid adaptive coupling weights.');
end
if any(any(diff(C_hist,1,1)<-1e-10))
    error('Coupling weights are not nondecreasing.');
end
fid=fopen([prefix '_Coupling.csv'],'w');
if fid<0,error('Cannot open coupling output.');end
fprintf(fid,'Time_s');
for j=1:11
    fprintf(fid,',%s',names{j});
end
fprintf(fid,'\n');
data=[t C_hist];
for k=1:size(data,1)
    fprintf(fid,'%.15g',data(k,1));
    fprintf(fid,',%.15g',data(k,2:end));
    fprintf(fid,'\n');
end
fclose(fid);

fid=fopen([prefix '_FinalWeights.csv'],'w');
if fid<0,error('Cannot open final weights output.');end
fprintf(fid,'Edge,InitialWeight,FinalWeight\n');
for j=1:11
    fprintf(fid,'%s,%.15g,%.15g\n',names{j},C_hist(1,j),C_hist(end,j));
    fprintf('%s: %.6f -> %.6f\n',names{j},C_hist(1,j),C_hist(end,j));
end
fclose(fid);

colors10=[1 0 0;0.24 0.65 0.12;0 0 1;1 0 1;0.20 0.39 1; ...
          0.68 0.34 0.9;0 0.68 0.75;1 0.38 0.05];
colors11=[0 0.447 0.741;0.85 0.325 0.098;0.466 0.674 0.188];

figure(10);clf;
set(gcf,'Color','w','Position',[100 100 950 630]);
hold on;
for j=1:8
    plot(t,C_hist(:,j),'Color',colors10(j,:),'LineWidth',1.4);
end
xlabel('t/s');
ylabel('Time-varying coupling gain c_{ij}(t)');
legend(names(1:8),'Location','northeast');
xlim([t(1) t(end)]);
ylim([0 1.12*max(max(C_hist(:,1:8)))]);
set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1, ...
    'XTick',0:2:t(end));
grid on;box on;hold off;
try
    print(gcf,[prefix '_Fig10.tif'],'-dtiff','-r600');
catch
    fprintf('Figure 10 TIFF export unavailable.\n');
end

figure(11);clf;
set(gcf,'Color','w','Position',[150 120 950 630]);
hold on;
for j=1:3
    plot(t,C_hist(:,8+j),'Color',colors11(j,:),'LineWidth',1.6);
end
xlabel('t/s');
ylabel('Time-varying coupling gain c_{i0}(t)');
legend(names(9:11),'Location','northeast');
xlim([t(1) t(end)]);
ylim([0 1.12*max(max(C_hist(:,9:11)))]);
set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1, ...
    'XTick',0:2:t(end));
grid on;box on;hold off;
try
    print(gcf,[prefix '_Fig11.tif'],'-dtiff','-r600');
catch
    fprintf('Figure 11 TIFF export unavailable.\n');
end
end

function [t,C_hist]=read_coupling_csv(filename)
fid=fopen(filename,'r');
if fid<0,error('Cannot open input CSV.');end
line=fgetl(fid);
fclose(fid);
if ~ischar(line),error('Input CSV has no header.');end
headers=strsplit(strtrim(line),',');
wanted={'Time_s','c12','c13','c14','c16','c23','c35','c46','c56','c10','c30','c50'};
idx=zeros(1,12);
for j=1:12
    hit=find(strcmp(headers,wanted{j}));
    if length(hit)~=1
        error('CSV must contain a unique column named %s.',wanted{j});
    end
    idx(j)=hit;
end
D=dlmread(filename,',',1,0);
if size(D,2)~=length(headers) || size(D,1)<2
    error('Invalid numeric trajectory CSV.');
end
t=D(:,idx(1));
C_hist=D(:,idx(2:end));
if any(~isfinite(t)) || any(diff(t)<=0) || abs(t(1))>1e-10
    error('Invalid time grid in trajectory CSV.');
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
s=K*(H*G);
U=-(C'.^2.*s)*G';
dZ=A*Z+B*U;
dH=A*H;
dC=kap.*C.*(s'.^2);
end
