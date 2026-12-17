function Comparison_04_Fig16(mode,displayEnd,plotStyle,layoutMode,benchmarkMode)
% Fig. 16: exponential-only time-varying threshold benchmark.
% The plant, control law, adaptive law, and event solver are inherited from Fig. 14.
% This is the same threshold ablation used in the revised Fig. 12/13 code,
% NOT a verified reproduction of the complete protocol in reference [23].
% Default: tuned20s plant/gains (as in Fig. 14/15), exploratory threshold
% (mu_ref=0.0125, selected in the previous Fig. 12/13 sensitivity study).
% benchmarkMode='matched' sets mu_ref=mu=0.05 for a controlled ablation.
% In both cases nu_ref=0.3, rho_ref=0; all proposed-method parameters remain intact.
% Actual integration and event detection; no fabricated points or target counts.
% MWORKS.Syslab 2026a compatibility precautions; native execution pending.
if nargin<1
    mode='tuned20s';
end
if nargin<2
    displayEnd=20;
end
if nargin<3
    plotStyle='dual';
end
if nargin<4
    layoutMode='fixed';
end
if nargin<5
    benchmarkMode='exploratory';
end
if ~strcmp(layoutMode,'fixed') && ~strcmp(layoutMode,'subplot')
    error('layoutMode must be fixed or subplot.');
end
if ~strcmp(plotStyle,'dual') && ~strcmp(plotStyle,'single')
    error('plotStyle must be dual or single.');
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
% Baseline leader-edge parameters carried from the previous Fig. 14 reconstruction.
pin_initial=[0.21;0.11;0.17];
pin_kappa=[1.58;0.27;0.89];
if strcmp(mode,'tuned7s')
    pin_initial=[0.330477;0.168628;0.132279];
    pin_kappa=[1.83024;0.210417;0.981923];
elseif strcmp(mode,'tuned20s')
    % Same additional leader-edge gains as the latest Fig. 14/15.
    % These are not verified original manuscript settings.
    pin_initial=[0.14;0.08;0.12];
    pin_kappa=[1.05;0.18;0.65];
elseif strcmp(mode,'uniform')
    pin_initial=c0*ones(3,1);
    pin_kappa=kappa*ones(3,1);
elseif ~strcmp(mode,'reference')
    error('Use reference, tuned20s, tuned7s, or uniform.');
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
nu_ref=nu;
rho_ref=0;
if strcmp(benchmarkMode,'matched')
    mu_ref=mu;
elseif strcmp(benchmarkMode,'exploratory')
    mu_ref=0.0125;
else
    error('benchmarkMode must be matched or exploratory.');
end

if ~isscalar(displayEnd) || ~isfinite(displayEnd) || displayEnd<=0 || displayEnd>Tend
    error('displayEnd must be in (0,20].');
end
[t,event_times,count,E_hist,C_hist,maxError,settleTime, ...
    Ypre,Ypost,Lpre,Lpost,Mpre,Mpost,fireY,fireL,fireM]= ...
    simulate_case(A,B,K,G,W,Z0,C_init,kap,delta,mu_ref,nu_ref,rho_ref,Tend,dt,tolerance);
tracking=sqrt(E_hist(:,1:N).^2+E_hist(:,N+1:2*N).^2+E_hist(:,2*N+1:3*N).^2);
prefix=['Fig16_' mode '_' benchmarkMode '_' plotStyle '_' layoutMode];
fprintf('Configuration: %s\n',mode);
fprintf('Simulation time: %.6g s; displayed time: %.6g s\n',Tend,displayEnd);
fprintf('Benchmark: exponential-only (%s)\n',benchmarkMode);
fprintf('Reference threshold parameters: mu=%.9g, nu=%.9g, rho=%.9g\n',mu_ref,nu_ref,rho_ref);
fprintf('Not a verified full reproduction of reference [23].\n');
fprintf('Leader-edge gains follow the selected Fig. 14/15 configuration.\n');
fprintf('Follower  Exponential-only events\n');
for i=1:N
    fprintf('%d %d\n',i,count(i));
    if any(fireL(1:count(i),i)-fireY(1:count(i),i)<-1e-10)
        error('Event log does not satisfy the triggering condition.');
    end
end
fprintf('Total exponential-only events: %d\n',sum(count));
fprintf('Componentwise settling time (tolerance %.3g): %.9g s\n',tolerance,settleTime);
fprintf('Final maximum component error: %.12g\n',maxError(end));
% With rho_ref=0 the threshold must be continuous and independent of resets.
expectedY=mu_ref*exp(-nu_ref*t);
if max(max(abs(Ypre-repmat(expectedY,1,N))))>1e-12 || ...
        max(max(abs(Ypre-Ypost)))>1e-12
    error('Exponential-only threshold consistency check failed.');
end
id=find(t<=displayEnd+1e-12);
peak=max(tracking(id,:),[],1);
save([prefix '_Result.mat'],'t','event_times','count','E_hist','C_hist', ...
    'maxError','settleTime','Ypre','Ypost','Lpre','Lpost','Mpre','Mpost', ...
    'fireY','fireL','fireM','tracking','peak','A','B','Q','P','K','Gamma', ...
    'edges','pins','allEdges','G','W','X0','x0_initial','Z0','C_init','kap', ...
    'c0','kappa','pin_initial','pin_kappa','delta','mu','nu','rho', ...
    'dt','Tend','tolerance','displayEnd','mode','plotStyle','layoutMode', ...
    'benchmarkMode','mu_ref','nu_ref','rho_ref');
fid=fopen([prefix '_Trajectory.csv'],'w');
if fid<0,error('Cannot open trajectory file.');end
fprintf(fid,'Time_s');
for i=1:N,fprintf(fid,',TrackingNorm%d',i);end
for i=1:N,fprintf(fid,',ThresholdPre%d',i);end
for i=1:N,fprintf(fid,',ThresholdPost%d',i);end
for i=1:N,fprintf(fid,',TriggerLHSPre%d',i);end
for i=1:N,fprintf(fid,',TriggerLHSPost%d',i);end
for i=1:N,fprintf(fid,',MeasurementNormPre%d',i);end
for i=1:N,fprintf(fid,',MeasurementNormPost%d',i);end
for d=1:3
    for i=1:N,fprintf(fid,',x%d%d_minus_x0%d',i,d,d);end
end
for j=1:size(allEdges,1)
    fprintf(fid,',c%d%d',allEdges(j,1),allEdges(j,2));
end
fprintf(fid,',MaxAbsError\n');
data=[t tracking Ypre Ypost Lpre Lpost Mpre Mpost E_hist C_hist maxError];
for k=1:size(data,1)
    fprintf(fid,'%.15g',data(k,1));
    fprintf(fid,',%.15g',data(k,2:end));
    fprintf(fid,'\n');
end
fclose(fid);
fid=fopen([prefix '_Events.csv'],'w');
if fid<0,error('Cannot open event file.');end
fprintf(fid,'Follower,Event,Time_s,TrackingNorm,MeasurementNormPre,ThresholdPre,TriggerLHSPre,TriggerMargin\n');
for i=1:N
    for j=1:count(i)
        te=event_times(j,i);
        ix=round(te/dt)+1;
        fprintf(fid,'%d,%d,%.9g,%.15g,%.15g,%.15g,%.15g,%.15g\n', ...
            i,j,te,tracking(ix,i),fireM(j,i),fireY(j,i),fireL(j,i),fireL(j,i)-fireY(j,i));
    end
end
fclose(fid);

% Use either explicitly positioned axes OR subplot, never both.
% Repeated subplot calls after moving earlier axes may remove overlapping axes.
figure(16);clf;
set(gcf,'Color','w','Position',[90 35 1180 880]);
blue=[0 0.28 0.82];
red=[0.82 0 0];
green=[0 0.55 0.12];
isDual=strcmp(plotStyle,'dual');
isFixed=strcmp(layoutMode,'fixed');
% Plot actual threshold values; no magnification of the data.
rightMax=1.2*mu_ref;
if displayEnd<=10
    xTicks=0:1:displayEnd;
else
    xTicks=0:2:displayEnd;
end
if isDual
    panelWidth=0.79;
else
    panelWidth=0.855;
end
% Fixed positions (normalized figure coordinates).
% F1: y=0.756, F2: y=0.622, ..., F6: y=0.086.
% All six panels fit below the separate legend strip.
bottom=0.086;
panelHeight=0.111;
panelPitch=0.134;
for i=1:N
    if isFixed
        pos=[0.105,bottom+(N-i)*panelPitch,panelWidth,panelHeight];
        ax=axes('Position',pos);
    else
        ax=subplot(N,1,i);
    end
    if isDual
        yyaxis left;
    end
    hold on;
    h1=plot(t(id),tracking(id,i),'-','Color',blue,'LineWidth',1.15);
    te=event_times(1:count(i),i);
    te=te(te<=displayEnd+1e-12);
    ie=round(te/dt)+1;
    % Empty event sets use an invisible NaN marker for a consistent legend.
    if isempty(te)
        te=NaN;
        markerValues=NaN;
    else
        markerValues=tracking(ie,i);
    end
    try
        h3=plot(te,markerValues,'o','Color',red,'MarkerSize',3, ...
            'MarkerFaceColor','none','LineWidth',0.7,'LineStyle','none');
    catch
        h3=plot(te,markerValues,'ro');
    end
    h4=plot([0 displayEnd],[peak(i) peak(i)],'--','Color',green,'LineWidth',0.8);
    if isDual
        top=max(1e-8,1.12*peak(i));
    else
        top=1.12*max([peak(i);Ypre(id,i);Ypost(id,i);1e-8]);
    end
    ylim([0 top]);
    set(gca,'YTick',[0 peak(i)],'YTickLabel',{'0',sprintf('%.3f',peak(i))}, ...
        'YColor',[0.1 0.1 0.1]);
    ylabel(sprintf('F%d',i));
    yplot=Ypost(id,i);
    if isDual
        yyaxis right;hold on;
        h2=plot(t(id),yplot,'--','Color',red,'LineWidth',0.95);
        ylim([0 rightMax]);
        set(gca,'YTick',linspace(0,rightMax,4), ...
            'YTickLabel',{sprintf('%.3f',0),sprintf('%.3f',rightMax/3), ...
            sprintf('%.3f',2*rightMax/3),sprintf('%.3f',rightMax)}, ...
            'YColor',red);
        yyaxis left;
    else
        h2=plot(t(id),yplot,'--','Color',red,'LineWidth',0.95);
    end
    xlim([0 displayEnd]);
    set(gca,'FontName','Times New Roman','FontSize',10,'LineWidth',0.8,'XTick',xTicks);
    grid on;box on;
    if i<N
        set(gca,'XTickLabel',[]);
    else
        xlabel('t/s');
    end
    % In automatic-layout mode use a normal legend inside the first panel.
    % Do not reposition axes or add a separate legend axes.
    if ~isFixed && i==1
        if isDual
            legend([h1 h2 h3 h4],{'Tracking error (left)','Exponential threshold (right)', ...
                'Triggering instant','Tracking-error peak'},'Location','northeast');
        else
            legend([h1 h2 h3 h4],{'Tracking error','Exponential threshold', ...
                'Triggering instant','Tracking-error peak'},'Location','northeast');
        end
    end
    hold off;
end
if isFixed
    % Separate legend axes lies strictly above F1; no subplot is called afterward.
    axes('Position',[0.105,0.915,0.79,0.065]);
    hold on;
    plot([0.03 0.11],[0.72 0.72],'-','Color',blue,'LineWidth',1.15);
    plot([0.03 0.11],[0.28 0.28],'--','Color',red,'LineWidth',0.95);
    try
        plot(0.57,0.72,'o','Color',red,'MarkerSize',4,'MarkerFaceColor','none','LineStyle','none');
    catch
        plot(0.57,0.72,'ro');
    end
    plot([0.53 0.61],[0.28 0.28],'--','Color',green,'LineWidth',0.8);
    if isDual
        text(0.13,0.72,'Tracking error (left)','FontName','Times New Roman','FontSize',10);
        text(0.13,0.28,'Exponential threshold (right)','FontName','Times New Roman','FontSize',10);
    else
        text(0.13,0.72,'Tracking error','FontName','Times New Roman','FontSize',10);
        text(0.13,0.28,'Exponential threshold','FontName','Times New Roman','FontSize',10);
    end
    text(0.625,0.72,'Triggering instant','FontName','Times New Roman','FontSize',10);
    text(0.625,0.28,'Tracking-error peak','FontName','Times New Roman','FontSize',10);
    xlim([0 1]);ylim([0 1]);axis off;hold off;
end
try
    print(gcf,[prefix '.tif'],'-dtiff','-r600');
catch
    fprintf('TIFF export unavailable; use the graphics export menu.\n');
end
end

function [t,event_times,count,E_hist,C_hist,maxError,settleTime, ...
    Ypre,Ypost,Lpre,Lpost,Mpre,Mpost,fireY,fireL,fireM]= ...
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
Ypre=zeros(nSteps+1,N);Ypost=Ypre;
Lpre=Ypre;Lpost=Ypre;Mpre=Ypre;Mpost=Ypre;
fireY=zeros(nSteps,N);fireL=fireY;fireM=fireY;
[Ypost(1,:),Lpost(1,:),Mpost(1,:)]=diagnostics(Z,H,C,K,G,W,delta,mu,nu,rho,t(1));
Ypre(1,:)=Ypost(1,:);Lpre(1,:)=Lpost(1,:);Mpre(1,:)=Mpost(1,:);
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
    [Ypre(k+1,:),Lpre(k+1,:),Mpre(k+1,:)]= ...
        diagnostics(Z,H,C,K,G,W,delta,mu,nu,rho,currentTime);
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
            fireY(count(i),i)=y(i);
            fireL(count(i),i)=Dcoef(i)*(K*e(:,i))^2-Scoef(i);
            fireM(count(i),i)=sqrt(sum(e(:,i).^2));
            triggered_now(i)=true;
        end
        H(:,triggered)=Z(:,triggered);
    end
    [Ypost(k+1,:),Lpost(k+1,:),Mpost(k+1,:)]= ...
        diagnostics(Z,H,C,K,G,W,delta,mu,nu,rho,currentTime);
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

function [y,L,m]=diagnostics(Z,H,C,K,G,W,delta,mu,nu,rho,t)
e=H-Z;
s=K*(H*G);
Dcoef=(W*(1+delta*C.^2))';
Scoef=0.25*(W*(C.*(s'.^2)))';
m=sqrt(sum(e.^2,1));
y=mu*exp(-nu*t)+rho*sum(e.^2,1);
L=Dcoef.*(K*e).^2-Scoef;
end
