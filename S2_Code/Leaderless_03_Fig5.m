

clear;
clc;
close all;


N = 6;

Ag = [
    0 1 1 1 0 1;
    1 0 1 0 0 0;
    1 1 0 0 1 0;
    1 0 0 0 0 1;
    0 0 1 0 0 1;
    1 0 0 1 1 0
];

edges = [
    1 2;
    1 3;
    1 4;
    1 6;
    2 3;
    3 5;
    4 6;
    5 6
];

nEdges = size(edges,1);


A = [
    0  1  0;
    0  0  1;
    0 -1  0
];

B = [0;0;1];

Q = eye(3);
P = [
    2.436358826845201 1.967922166573262 1.000000000000000;
    1.967922166573262 3.794564541075101 1.436358826845201;
    1.000000000000000 1.436358826845201 1.967922166573262
];

K = B'*P;

Gamma = K'*K;


X0 = [
     0.42 -0.44  0.92 -0.86  1.23 -0.68;
     1.23  0.56 -0.91  1.25 -0.57  0.12;
    -0.56  0.12  1.23 -0.67  0.91 -0.46
];


delta = 1.0;
kappa = 0.3;

mu  = 0.05;
nu  = 0.3;
rho = 0.3;

c0 = 0.01;


Tend = 20;
dt = 0.001;

nSteps = round(Tend/dt);
t = (0:nSteps)'*dt;

X = X0;
Xhat = X0;

C = c0*ones(nEdges,1);


E1 = zeros(nSteps+1,5);
E2 = zeros(nSteps+1,5);
E3 = zeros(nSteps+1,5);

E1(1,:) = X(1,2:6)-X(1,1);
E2(1,:) = X(2,2:6)-X(2,1);
E3(1,:) = X(3,2:6)-X(3,1);

C_hist = zeros(nSteps+1,nEdges);
C_hist(1,:) = C';

event_count = zeros(1,N);
event_times = zeros(nSteps,N);


for k = 1:nSteps

    kX = zeros(3,N,4);
    kH = zeros(3,N,4);
    kC = zeros(nEdges,4);

    for stage = 1:4

        if stage == 1

            Xs = X;
            Hs = Xhat;
            Cs = C;

        elseif stage == 2

            Xs = X + 0.5*dt*kX(:,:,1);
            Hs = Xhat + 0.5*dt*kH(:,:,1);
            Cs = C + 0.5*dt*kC(:,1);

        elseif stage == 3

            Xs = X + 0.5*dt*kX(:,:,2);
            Hs = Xhat + 0.5*dt*kH(:,:,2);
            Cs = C + 0.5*dt*kC(:,2);

        else

            Xs = X + dt*kX(:,:,3);
            Hs = Xhat + dt*kH(:,:,3);
            Cs = C + dt*kC(:,3);

        end

        U = zeros(1,N);

        for p = 1:nEdges

            i = edges(p,1);
            j = edges(p,2);

            dij = Hs(:,i)-Hs(:,j);

            qij = (K*dij)^2;
            cij = Cs(p);

            coupling = cij^2*(K*dij);

            U(i) = U(i)-coupling;
            U(j) = U(j)+coupling;

            kC(p,stage) = kappa*cij*qij;

        end

        kX(:,:,stage) = A*Xs+B*U;
        kH(:,:,stage) = A*Hs;

    end

    X = X+(dt/6)*( ...
        kX(:,:,1)+2*kX(:,:,2)+ ...
        2*kX(:,:,3)+kX(:,:,4));

    Xhat = Xhat+(dt/6)*( ...
        kH(:,:,1)+2*kH(:,:,2)+ ...
        2*kH(:,:,3)+kH(:,:,4));

    C = C+(dt/6)*( ...
        kC(:,1)+2*kC(:,2)+ ...
        2*kC(:,3)+kC(:,4));


    currentTime = k*dt;

    triggered_now = false(1,N);

    for pass = 1:N

        D = zeros(1,N);
        S = zeros(1,N);

        for p = 1:nEdges

            i = edges(p,1);
            j = edges(p,2);

            dij = Xhat(:,i)-Xhat(:,j);
            sij = K*dij;
            qij = sij^2;
            cij = C(p);

            Dij = 1+delta*cij^2;
            Sij = 0.25*cij*qij;

            D(i) = D(i)+Dij;
            D(j) = D(j)+Dij;
            S(i) = S(i)+Sij;
            S(j) = S(j)+Sij;

        end

        Em = Xhat-X;
        g = (K*Em).^2;
        e2 = sum(Em.^2,1);

        threshold = mu*exp(-nu*currentTime)*ones(1,N)+rho*e2;

        f = D.*g-S-threshold;

        triggered = find((f>=0)&(~triggered_now));

        if isempty(triggered)
            break;
        end

        for m = 1:length(triggered)

            i = triggered(m);
            event_count(i) = event_count(i)+1;
            event_times(event_count(i),i) = currentTime;
            triggered_now(i) = true;

        end

        Xhat(:,triggered) = X(:,triggered);

    end

    E1(k+1,:) = X(1,2:6)-X(1,1);
    E2(k+1,:) = X(2,2:6)-X(2,1);
    E3(k+1,:) = X(3,2:6)-X(3,1);

    C_hist(k+1,:) = C';

end


Eall = [E1 E2 E3];

maxError = max(abs(Eall),[],2);

tolerance = 0.10;

badIndex = find(maxError > tolerance);

if isempty(badIndex)

    settleTime = 0;

elseif badIndex(end) < length(t)

    settleTime = t(badIndex(end)+1);

else

    settleTime = NaN;

end

idx6 = round(6/dt)+1;
idx8 = round(8/dt)+1;
maxErrorAfter8 = max(maxError(idx8:end));
reached8s = maxErrorAfter8 <= tolerance;

fprintf('Maximum error from 8 to 20 s: %.6f\n',maxErrorAfter8);
if reached8s
    fprintf('8 s settling criterion: PASS\n');
else
    fprintf('8 s settling criterion: NOT REACHED\n');
end

fprintf('\n');
fprintf('Leaderless experiment using the manuscript parameters: c0 = 0.01.\n');
fprintf('----------------------------------------\n');
fprintf('Initial coupling weight: %.4f\n',c0);
fprintf('Maximum relative error at 6 s: %.6f\n', ...
    maxError(idx6));
fprintf('Maximum relative error at 8 s: %.6f\n', ...
    maxError(idx8));
fprintf('Maximum relative error at 20 s: %.6f\n', ...
    maxError(end));

if ~isnan(settleTime)

    fprintf('Settling time (tolerance = %.2f): %.4f s\n', ...
        tolerance,settleTime);

else

    fprintf('Settling criterion not reached by 20 s.\n');

end

fprintf('\nAgent   Number of dynamic events\n');

for i = 1:N

    fprintf('%3d           %5d\n',i,event_count(i));

end


plotStep = 1;
idx = 1:plotStep:(nSteps+1);

tp = t(idx);
Cp = C_hist(idx,:);

figure(5);
clf;

set(gcf,'Color','w');
set(gcf,'Position',[100 80 980 620]);

hold on;

p1 = plot(tp,Cp(:,1),'r-','LineWidth',1.6);
p2 = plot(tp,Cp(:,2),'g-','LineWidth',1.6);
p3 = plot(tp,Cp(:,3),'b-','LineWidth',1.6);
p4 = plot(tp,Cp(:,4),'m-','LineWidth',1.6);

p5 = plot(tp,Cp(:,5), ...
    'Color',[0.50 0.20 0.80], ...
    'LineWidth',1.6);

p6 = plot(tp,Cp(:,6), ...
    'Color',[0.35 0.35 0.35], ...
    'LineWidth',1.6);

p7 = plot(tp,Cp(:,7),'c-','LineWidth',1.6);

p8 = plot(tp,Cp(:,8), ...
    'Color',[0.90 0.45 0.00], ...
    'LineWidth',1.6);

xlim([0 20]);
ymax = max(2.0,ceil(1.05*max(max(C_hist))*5)/5);
ylim([0 ymax]);

set(gca,'XTick',0:2:20);
set(gca,'YTick',0:0.2:ymax);
set(gca,'FontName','Times New Roman');
set(gca,'FontSize',12);
set(gca,'LineWidth',1.0);

xlabel('t/s','FontSize',14);
ylabel('Time-varying coupling gain c_{ij}(t)', ...
    'FontSize',14);

grid on;
box on;

legend([p1 p2 p3 p4 p5 p6 p7 p8], ...
    {'c_{12}','c_{13}','c_{14}','c_{16}', ...
     'c_{23}','c_{35}','c_{46}','c_{56}'}, ...
    'Location','northeast');

hold off;


fprintf('\nFinal adaptive coupling weights:\n');
for p = 1:nEdges
    fprintf('c_%d%d(20 s) = %.9f\n',edges(p,1),edges(p,2),C_hist(end,p));
end

minIncrement = min(min(diff(C_hist)));
if minIncrement < -1e-10
    warning('Nonmonotonic coupling weight detected.');
end

save('Fig5_Paper_Settings_Result.mat', ...
    't','C_hist','E1','E2','E3','event_times','event_count', ...
    'edges','Ag','X0','A','B','Q','P','K','Gamma', ...
    'c0','kappa','mu','nu','rho','delta','dt','Tend', ...
    'maxError','settleTime','tolerance','maxErrorAfter8','reached8s');

fid = fopen('Fig5_Paper_Settings_Data.csv','w');
if fid < 0
    error('Cannot open CSV output file.');
end
fprintf(fid,'Time_s,c12,c13,c14,c16,c23,c35,c46,c56\n');
for k = 1:length(t)
    fprintf(fid,'%.6f',t(k));
    for p = 1:nEdges
        fprintf(fid,',%.15g',C_hist(k,p));
    end
    fprintf(fid,'\n');
end
fclose(fid);

try
    print(gcf,'Fig5_Paper_Settings.tif','-dtiff','-r600');
catch
    fprintf('TIFF export is unavailable in this environment.\n');
end

fid = fopen('Fig5_Paper_Settings_Event_Log.csv','w');
if fid < 0
    error('Cannot open event log.');
end
fprintf(fid,'Agent,Event,Time_s\n');
for i = 1:N
    for j = 1:event_count(i)
        fprintf(fid,'%d,%d,%.6f\n',i,j,event_times(j,i));
    end
end
fclose(fid);

fprintf('\nTotal dynamic events: %d\n',sum(event_count));
fprintf('Fig 5 simulation completed.\n');
