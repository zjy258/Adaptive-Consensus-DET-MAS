function LeaderFollower_01_Fig7_Fig8_ThresholdStudy(run_full_scan,use_common_pin_parameters)
% Leader-follower comparison for Fig 7 and Fig 8.
% All plotted events are obtained from numerical closed-loop integration.
% Exploratory comparison: fixed threshold equals the terminal exponential term.
% This is a disclosed NEW reference setting, not an original-paper parameter.
% The complete scan also includes initial-matched and time-average-matched
% reference cases. The reduction is calculated from the simulated events.
% Use the optional argument true to reproduce the full threshold study.
% The manuscript does not separately specify the numerical fixed threshold.
% Event detection is performed on the integration grid, with same-time resets.

if nargin < 1
    run_full_scan = false;
end
if nargin < 2
    use_common_pin_parameters = false;
end
clc;
close all;

N = 6;
A = [0 1 0; 0 0 1; 0 -1 0];
B = [0; 0; 1];
Q = eye(3);
P = [2.436358826845201 1.967922166573262 1.000000000000000;
     1.967922166573262 3.794564541075101 1.436358826845201;
     1.000000000000000 1.436358826845201 1.967922166573262];
K = B'*P;
Gamma = K'*K;

edges = [1 2; 1 3; 1 4; 1 6; 2 3; 3 5; 4 6; 5 6];
nEdges = size(edges,1);
pins = [1 3 5];
nPins = length(pins);
G = zeros(N,nEdges+nPins);
for p = 1:nEdges
    G(edges(p,1),p) = 1;
    G(edges(p,2),p) = -1;
end
for p = 1:nPins
    G(pins(p),nEdges+p) = 1;
end
W = abs(G);
Wf = W(:,1:nEdges);
Ag = Wf*Wf' - diag(sum(Wf,2));
a0 = zeros(1,N);
a0(pins) = 1;
Theta = diag(a0);
allEdges = [edges; pins' zeros(nPins,1)];

X0 = [ 0.42 -0.44  0.92 -0.86  1.23 -0.68;
       1.23  0.57 -0.91  1.24 -0.57  0.12;
      -0.57  0.12  1.23 -0.67  0.91 -0.46];
x0_initial = [0.5;0.3;0.1];
Z0 = X0-repmat(x0_initial,1,N);

c0 = 0.01;
kappa = 0.3;

% Leader-edge parameters are not separately quantified in the manuscript.
% The default retains the earlier Fig 9 candidate; both mechanisms use
% identical leader-edge parameters. This is not the recovered original setup.
if use_common_pin_parameters
    pin_initial = [0.01;0.01;0.01];
    pin_kappa = [0.3;0.3;0.3];
    configuration = 'common_parameters';
else
    pin_initial = [0.21;0.11;0.17];
    pin_kappa = [1.58;0.27;0.89];
    configuration = 'prior_fig9';
end
C_init = [c0*ones(nEdges,1);pin_initial];
kap = [kappa*ones(nEdges,1);pin_kappa];
delta = 1;
mu = 0.05;
nu = 0.3;
rho = 0.3;

Tend = 20;
% All paper-specified parameters above remain unchanged.
% The following fixed threshold is selected by terminal baseline matching.
static_threshold = mu*exp(-nu*Tend);
dt = 0.001;
tolerance = 0.1;

[t,times_static,count_static,X_static,C_static,E_static, ...
    maxError_static,settle_static] = simulate_case( ...
    false,A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho, ...
    static_threshold,Tend,dt,tolerance);

[td,times_dynamic,count_dynamic,X_dynamic,C_dynamic,E_dynamic, ...
    maxError_dynamic,settle_dynamic] = simulate_case( ...
    true,A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho, ...
    static_threshold,Tend,dt,tolerance);

if any(t~=td)
    error('Static and dynamic simulations have different time grids.');
end

leader_hist = [x0_initial(1)+sin(t)*x0_initial(2)+(1-cos(t))*x0_initial(3), ...
    cos(t)*x0_initial(2)+sin(t)*x0_initial(3), ...
    -sin(t)*x0_initial(2)+cos(t)*x0_initial(3)];
leader_expanded = [repmat(leader_hist(:,1),1,N) ...
    repmat(leader_hist(:,2),1,N) repmat(leader_hist(:,3),1,N)];
X_static = E_static+leader_expanded;
X_dynamic = E_dynamic+leader_expanded;

timesS = cell(1,N);
timesD = cell(1,N);
reduction_pct = NaN*ones(1,N);

for i = 1:N
    timesS{i} = times_static(1:count_static(i),i)';
    timesD{i} = times_dynamic(1:count_dynamic(i),i)';
    if length(timesS{i}) ~= count_static(i) || ...
            length(timesD{i}) ~= count_dynamic(i)
        error('Event count mismatch.');
    end
    if count_static(i)>0
        reduction_pct(i) = 100*(count_static(i)-count_dynamic(i))/count_static(i);
    end
end

total_static = sum(count_static);
total_dynamic = sum(count_dynamic);
total_reduction = NaN;
if total_static>0
    total_reduction = 100*(total_static-total_dynamic)/total_static;
end

fprintf('\nConfiguration = %s\n',configuration);
fprintf('Leader-edge initial weights: %.6g %.6g %.6g\n',pin_initial);
fprintf('Leader-edge adaptation gains: %.6g %.6g %.6g\n',pin_kappa);
fprintf('Terminal-matched fixed threshold = %.15g\n',static_threshold);
fprintf('Simulation duration = %.3f s; step = %.6f s\n',Tend,dt);
fprintf('Follower Static   Dynamic   Reduction(%%)\n');
for i = 1:N
    fprintf('%3d     %5d     %5d       %8.2f\n', ...
        i,count_static(i),count_dynamic(i),reduction_pct(i));
end
fprintf('Total static events = %d\n',total_static);
fprintf('Total dynamic events = %d\n',total_dynamic);
fprintf('Overall trigger reduction = %.6f %%\n',total_reduction);
fprintf('Static settling time (tol=%.3f): %.6f s\n',tolerance,settle_static);
fprintf('Dynamic settling time (tol=%.3f): %.6f s\n',tolerance,settle_dynamic);
fprintf('Static final maximum error = %.9f\n',maxError_static(end));
fprintf('Dynamic final maximum error = %.9f\n',maxError_dynamic(end));

save([configuration '_Fig7_Fig8_TerminalMatched_Result.mat'],'t','times_static','times_dynamic', ...
    'count_static','count_dynamic','timesS','timesD','reduction_pct', ...
    'total_static','total_dynamic','total_reduction', ...
    'X_static','X_dynamic','C_static','C_dynamic','E_static','E_dynamic', ...
    'maxError_static','maxError_dynamic','settle_static','settle_dynamic', ...
    'A','B','Q','P','K','Gamma','edges','Ag','G','W','X0','x0_initial','leader_hist','c0','kappa','pin_initial','pin_kappa', ...
    'pins','a0','Theta','allEdges','C_init','kap','configuration', ...
    'delta','mu','nu','rho','static_threshold','Tend','dt','tolerance');

write_event_log([configuration '_Fig7_Fig8_TerminalMatched_Events.csv'],times_static,count_static, ...
    times_dynamic,count_dynamic);
write_trajectory([configuration '_Fig7_Fig8_TerminalMatched_Static_Trajectory.csv'],t,X_static, ...
    E_static,C_static,maxError_static,allEdges);
write_trajectory([configuration '_Fig7_Fig8_TerminalMatched_Dynamic_Trajectory.csv'],t,X_dynamic, ...
    E_dynamic,C_dynamic,maxError_dynamic,allEdges);

fid = fopen([configuration '_Fig7_Fig8_TerminalMatched_Trigger_Counts.csv'],'w');
if fid<0
    error('Cannot open count output file.');
end
fprintf(fid,'Follower,Static,Dynamic,Reduction_pct\n');
for i = 1:N
    fprintf(fid,'%d,%d,%d,%.15g\n',i,count_static(i),count_dynamic(i),reduction_pct(i));
end
fprintf(fid,'Total,%d,%d,%.15g\n',total_static,total_dynamic,total_reduction);
fclose(fid);


% Recompute the initial, time-average and terminal-matched references.
% The optional complete scan is not used to force any target reduction.
write_threshold_study(run_full_scan,A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho,Tend,dt,tolerance,configuration);

figure(7);
clf;
set(gcf,'Color','w','Position',[90 70 1300 560]);
hold on;
for i = 1:N
    ts = timesS{i};
    td = timesD{i};
    hs = plot(ts,(i-0.06)*ones(size(ts)),'r.','MarkerSize',3);
    hd = plot(td,(i+0.11)*ones(size(td)),'b.','MarkerSize',3);
    if i==1
        hS = hs;
        hD = hd;
    end
end
xlim([0 Tend]);
ylim([0.5 N+0.6]);
set(gca,'XTick',0:2:Tend,'YTick',1:N);
set(gca,'YTickLabel',{'Follower 1','Follower 2','Follower 3','Follower 4','Follower 5','Follower 6'});
set(gca,'FontName','Times New Roman','FontSize',12,'LineWidth',1);
xlabel('t/s');
ylabel('Follower index');
legend([hS hD],{'Static (terminal matched)','Dynamic threshold'},'Location','northeast');
grid on;
box on;
hold off;
try
    print(gcf,[configuration '_Fig7_TerminalMatched.tif'],'-dtiff','-r600');
catch
    fprintf('Fig 7 TIFF export unavailable; use the graphics export menu.\n');
end

figure(8);
clf;
set(gcf,'Color','w','Position',[160 100 920 620]);
blueColor = [0.0000 0.4470 0.7410];
orangeColor = [0.8500 0.3250 0.0980];
greenColor = [0.4660 0.6740 0.1880];
x = 1:N;
xStatic = x-0.18;
xDynamic = x+0.18;
yyaxis left;
hold on;
bS = bar(xStatic,count_static,0.32);
bD = bar(xDynamic,count_dynamic,0.32);
set(bS,'FaceColor',blueColor,'EdgeColor',[0 0 0]);
set(bD,'FaceColor',orangeColor,'EdgeColor',[0 0 0]);
maxCount = max([count_static count_dynamic]);
leftMax = max(10,10*ceil(1.3*maxCount/10));
xlim([0.5 N+0.5]);
ylim([0 leftMax]);
set(gca,'XTick',1:N,'FontName','Times New Roman','FontSize',12,'LineWidth',1);
xlabel('Follower Index');
ylabel('Number of triggers');
for i = 1:N
    text(xStatic(i),count_static(i)+0.018*leftMax,sprintf('%d',count_static(i)), ...
        'HorizontalAlignment','center');
    text(xDynamic(i),count_dynamic(i)+0.018*leftMax,sprintf('%d',count_dynamic(i)), ...
        'HorizontalAlignment','center');
end
grid on;
box on;

yyaxis right;
hold on;
hp = plot(x,reduction_pct,'-o','Color',greenColor,'LineWidth',1.8);
validR = reduction_pct(~isnan(reduction_pct));
if isempty(validR)
    rightMin = -10;
    rightMax = 10;
else
    rightMin = min(-5,10*floor(min(validR)/10)-5);
    rightMax = max(5,10*ceil(max(validR)/10)+5);
end
ylim([rightMin rightMax]);
ylabel('Trigger Reduction Rate (%)');
set(gca,'YColor',greenColor);
for i = 1:N
    if ~isnan(reduction_pct(i))
        text(x(i),reduction_pct(i)+0.02*(rightMax-rightMin), ...
            sprintf('%.2f%%',reduction_pct(i)), ...
            'HorizontalAlignment','center','Color',greenColor);
    end
end
legend([bS bD hp],{'Static (terminal matched)','Dynamic Threshold','Trigger Reduction (%)'}, ...
    'Location','northeast');
hold off;
try
    print(gcf,[configuration '_Fig8_TerminalMatched.tif'],'-dtiff','-r600');
catch
    fprintf('Fig 8 TIFF export unavailable; use the graphics export menu.\n');
end

end

function [t,event_times,count,X_hist,C_hist,E_hist,maxError,settleTime] = ...
    simulate_case(isDynamic,A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho, ...
    static_threshold,Tend,dt,tolerance)

N = size(Z0,2);
nEdges = size(G,2);
nSteps = round(Tend/dt);
t = (0:nSteps)'*dt;

% X and H below are relative states Z=x_i-x_0 and H=xhat_i-x_0.
% The autonomous leader cancels exactly at every RK4 stage.
X = Z0;
H = Z0;
C = C_init;
count = zeros(1,N);
event_times = zeros(nSteps,N);
X_hist = zeros(nSteps+1,3*N);
C_hist = zeros(nSteps+1,nEdges);
E_hist = zeros(nSteps+1,3*N);

X_hist(1,:) = reshape(X',1,3*N);
C_hist(1,:) = C';
E_hist(1,:) = reshape(X',1,3*N);

for k = 1:nSteps

    [x1,h1,c1] = rhs(X,H,C,A,B,K,G,kap);
    [x2,h2,c2] = rhs(X+0.5*dt*x1,H+0.5*dt*h1,C+0.5*dt*c1,A,B,K,G,kap);
    [x3,h3,c3] = rhs(X+0.5*dt*x2,H+0.5*dt*h2,C+0.5*dt*c2,A,B,K,G,kap);
    [x4,h4,c4] = rhs(X+dt*x3,H+dt*h3,C+dt*c3,A,B,K,G,kap);

    X = X+(dt/6)*(x1+2*x2+2*x3+x4);
    H = H+(dt/6)*(h1+2*h2+2*h3+h4);
    C = C+(dt/6)*(c1+2*c2+2*c3+c4);

    currentTime = t(k+1);
    if any(~isfinite(X(:))) || any(~isfinite(H(:))) || any(~isfinite(C))
        error('Nonfinite numerical solution.');
    end

    % Each event is a broadcast from one agent; t=0 is initialization.
    % Recompute neighboring trigger functions after simultaneous resets.
    triggered_now = false(1,N);

    for pass = 1:N

        s = K*(H*G);
        Dcoef = (W*(1+delta*C.^2))';
        Scoef = 0.25*(W*(C.*(s'.^2)))';
        e = H-X;

        if isDynamic
            y = mu*exp(-nu*currentTime)+rho*sum(e.^2,1);
        else
            y = static_threshold*ones(1,N);
        end

        f = Dcoef.*(K*e).^2-Scoef-y;
        triggered = find((f>=0)&(~triggered_now));

        if isempty(triggered)
            break;
        end

        for j = 1:length(triggered)
            i = triggered(j);
            count(i) = count(i)+1;
            event_times(count(i),i) = currentTime;
            triggered_now(i) = true;
        end

        H(:,triggered) = X(:,triggered);

    end

    X_hist(k+1,:) = reshape(X',1,3*N);
    C_hist(k+1,:) = C';
    E_hist(k+1,:) = reshape(X',1,3*N);

end

if min(min(diff(C_hist))) < -1e-10
    error('Adaptive weights are not monotone.');
end
for i = 1:N
    if count(i)>1
        if any(diff(event_times(1:count(i),i))<=0)
            error('Repeated or unordered event times.');
        end
    end
end

maxError = max(abs(E_hist),[],2);
outside = find(maxError>tolerance);
settleTime = NaN;
if isempty(outside)
    settleTime = 0;
elseif outside(end)<length(t)
    settleTime = t(outside(end)+1);
end

end

function [dX,dH,dC] = rhs(X,H,C,A,B,K,G,kap)

s = K*(H*G);
U = -(C'.^2.*s)*G';
dX = A*X+B*U;
dH = A*H;
dC = kap.*C.*(s'.^2);

end

function write_event_log(filename,ts,ns,td,nd)

fid = fopen(filename,'w');
if fid<0
    error('Cannot open event output file.');
end
fprintf(fid,'Mechanism,Follower,Event,Time_s\n');
for i = 1:length(ns)
    for j = 1:ns(i)
        fprintf(fid,'Static,%d,%d,%.6f\n',i,j,ts(j,i));
    end
    for j = 1:nd(i)
        fprintf(fid,'Dynamic,%d,%d,%.6f\n',i,j,td(j,i));
    end
end
fclose(fid);

end

function write_trajectory(filename,t,X,E,C,maxError,edges)

fid = fopen(filename,'w');
if fid<0
    error('Cannot open trajectory output file.');
end
N = size(X,2)/3;
fprintf(fid,'Time_s');
for d = 1:3
    for i = 1:N
        fprintf(fid,',x%d%d',i,d);
    end
end
for d = 1:3
    for i = 1:N
        fprintf(fid,',x%d%d_minus_x0%d',i,d,d);
    end
end
for p = 1:size(edges,1)
    fprintf(fid,',c%d%d',edges(p,1),edges(p,2));
end
fprintf(fid,',MaxAbsError\n');
for k = 1:length(t)
    fprintf(fid,'%.6f',t(k));
    row = [X(k,:) E(k,:) C(k,:) maxError(k)];
    for j = 1:length(row)
        fprintf(fid,',%.15g',row(j));
    end
    fprintf(fid,'\n');
end
fclose(fid);

end


function write_threshold_study(run_full_scan,A,B,K,G,W,Z0,C_init,kap,delta,mu,nu,rho,Tend,dt,tolerance,configuration)

% Matching rules refer only to the exponential part of the dynamic threshold.
initial = mu;
average = mu*(1-exp(-nu*Tend))/(nu*Tend);
terminal = mu*exp(-nu*Tend);
refs = [initial average terminal];

if run_full_scan
    step_values = [dt dt/2 dt/4];
else
    step_values = dt;
end

fid = fopen(['Fig7_Fig8_' configuration '_ThresholdStudy_Native_Results.csv'],'w');
if fid<0
    error('Cannot open threshold-study output file.');
end
fprintf(fid,['Step_s,Static_threshold,Reference,Static_events,Dynamic_events,' ...
    'Reduction_pct,Static_settling_s,Dynamic_settling_s,' ...
    'Static_final_error,Dynamic_final_error,Static_tail_max_error,Dynamic_tail_max_error,' ...
    'Static_ISE,Dynamic_ISE,Static_feasible,Dynamic_feasible\n']);

% Common illustrative performance criteria for comparison, NOT theoretical
% guarantees or additional parameters from the manuscript.
settle_limit = 10;
final_limit = 0.01;
tail_limit = 0.02;

for q = 1:length(step_values)
    dstep = step_values(q);
    [tt,~,nd,~,~,ed,errd,sd] = simulate_case(true,A,B,K,G,W,Z0, ...
        C_init,kap,delta,mu,nu,rho,terminal,Tend,dstep,tolerance);
    id = round(15/dstep)+1;
    taild = max(errd(id:end));
    ised = dstep*sum(sum(ed(2:end,:).^2));
    goodd = (sd<=settle_limit)&&(errd(end)<=final_limit)&&(taild<=tail_limit);

    if run_full_scan && q<=2
        ths = unique([logspace(-4,-1,25) refs]);
    else
        ths = refs;
    end

    for j = 1:length(ths)
        th = ths(j);
        if abs(th-initial)<=1e-14
            rule = 'initial_matched';
        elseif abs(th-average)<=1e-14
            rule = 'time_average_matched';
        elseif abs(th-terminal)<=1e-14
            rule = 'terminal_matched';
        else
            rule = 'log_grid';
        end
        [ts,~,ns,~,~,es,errs,ss] = simulate_case(false,A,B,K,G,W,Z0, ...
            C_init,kap,delta,mu,nu,rho,th,Tend,dstep,tolerance);
        tails = max(errs(id:end));
        ises = dstep*sum(sum(es(2:end,:).^2));
        goods = (ss<=settle_limit)&&(errs(end)<=final_limit)&&(tails<=tail_limit);
        nstatic = sum(ns);
        ndynamic = sum(nd);
        if nstatic>0
            red = 100*(nstatic-ndynamic)/nstatic;
        else
            red = NaN;
        end
        fprintf(fid,['%.9g,%.15g,%s,%d,%d,%.12g,%.9g,%.9g,' ...
            '%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%d,%d\n'], ...
            dstep,th,rule,nstatic,ndynamic,red,ss,sd,errs(end),errd(end), ...
            tails,taild,ises,ised,goods,goodd);
        fprintf('dt=%g, %s, theta=%g, static=%d, dynamic=%d, reduction=%.2f %%\n', ...
            dstep,rule,th,nstatic,ndynamic,red);
    end
end
fclose(fid);
end
