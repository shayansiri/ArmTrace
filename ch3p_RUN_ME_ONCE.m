clc; close all; clear;
outdir = 'ch3p_output';
if ~exist(outdir,'dir'), mkdir(outdir); end
try, diary off; catch, end
logf = fullfile(outdir,'ch3p_log.txt');
if exist(logf,'file'), delete(logf); end
diary(logf);
set(0,'DefaultFigureVisible','off');
status = struct();
fprintf('CH3P_RUN_ME_ONCE started %s\nMATLAB release: %s\n\n',datestr(now),version);
g = 9.81;  Tsim = 20;
opt = odeset('RelTol',1e-7,'AbsTol',1e-9);
x0 = [pi/4; pi/2; 0; 0; 0; 0];

try
    fprintf('==== 1) link masses (Paul Table 6.5) ====\n');
    m = [9.29 5.01 4.25 1.08 0.63 0.51];
    fprintf('m1..m6 = %s kg; sum links 1-3 = %.2f kg; wrist (4-6) = %.2f kg; total = %.2f kg\n',mat2str(m),sum(m(1:3)),sum(m(4:6)),sum(m));
    status.s1 = 'ok';
catch ME
    status.s1 = ME.message;  fprintf('SECTION 1 FAILED: %s\n',ME.message);
end

try
    fprintf('\n==== 2) numeric example, q=[0 pi/3 0.1], qd=[1 0.5 0.1], qdd=[1 1 1] ====\n');
    q = [0; pi/3; 0.1];  qd = [1; 0.5; 0.1];  qdd = [1; 1; 1];
    for mp = [0 20]
        [M,Cq,G] = ch3p_MCG(q,qd,mp);
        tau = M*qdd + Cq + G;
        fprintf('--- payload mp = %g kg ---\n',mp);
        fprintf('M =\n'); disp(M);
        fprintf('C*qd = %s\nG = %s\n',mat2str(Cq',5),mat2str(G',5));
        fprintf('tau = M*qdd + C*qd + G = %s  (N m, N m, N)\n',mat2str(tau',5));
    end
    status.s2 = 'ok';
catch ME
    status.s2 = ME.message;  fprintf('SECTION 2 FAILED: %s\n',ME.message);
end

try
    fprintf('\n==== 3) validation ====\n');
    q = [0.3; 1.0; 0.4];  qd = [0.2; -0.1; 0.05];
    [M,Cq,G] = ch3p_MCG(q,qd,20);
    fprintf('symmetry  norm(M-M'') = %.3e; min eigenvalue of M = %.4f\n',norm(M-M'),min(eig(M)));
    h = 1e-6;
    Mp = ch3p_MCG(q+h*qd,qd,20);  Mm = ch3p_MCG(q-h*qd,qd,20);
    Mdot = (Mp-Mm)/(2*h);
    fprintf('power balance  qd''*(Mdot/2)*qd - qd''*C*qd = %.3e (should be ~0)\n',0.5*qd'*Mdot*qd - qd'*Cq);
    status.s3 = 'ok';
catch ME
    status.s3 = ME.message;  fprintf('SECTION 3 FAILED: %s\n',ME.message);
end

try
    fprintf('\n==== 4) static hold at the end pose [pi/2 pi/2 0.5] and hand formula ====\n');
    qf = [pi/2; pi/2; 0.5];
    [~,~,G0] = ch3p_MCG(qf,zeros(3,1),0);
    [~,~,G1] = ch3p_MCG(qf,zeros(3,1),10);
    t0 = G0(2);  slope = (G1(2)-G0(2))/10;
    fprintf('tau2(mp) = %.3f + %.3f*mp  N m\n',t0,slope);
    Tb = 180;
    for lam = [0 10 20 22]
        fprintf('spring lam = %2d kg m : mp_max(static hold, Tb=%d N m) = %.2f kg\n',lam,Tb,(Tb + g*lam - t0)/slope);
    end
    status.s4 = 'ok';
catch ME
    status.s4 = ME.message;  fprintf('SECTION 4 FAILED: %s\n',ME.message);
end

try
    fprintf('\n==== 5) Lyapunov matrix ====\n');
    k0 = diag([36 49 5])*5;  k1 = 2*sqrt(k0);
    A = [zeros(3) eye(3); -k0 , -k1];
    vecP = -(kron(eye(6),A') + kron(A',eye(6))) \ reshape(eye(6),[],1);
    P = reshape(vecP,6,6);  P = (P+P')/2;
    fprintf('residual = %.3e; min eig(P) = %.4f\n',norm(A'*P+P*A+eye(6)),min(eig(P)));
    status.s5 = 'ok';
catch ME
    status.s5 = ME.message;  fprintf('SECTION 5 FAILED: %s\n',ME.message);
    P = eye(6);
end

cases = {'ZERO','GRAV','GRAVSIN'};
res = struct();
for i = 1:3
    try
        kind = cases{i};
        fprintf('\n==== 6.%d) open loop case %d (%s) ====\n',i,i,kind);
        tend = [0.6 3 2];
        [t,x] = ode45(@(t,x) ch3p_rhs(t,x,kind,1,P),[0 tend(i)],x0,opt);
        res.(['open' num2str(i)]).t = t;  res.(['open' num2str(i)]).x = x;
        fprintf('final state: %s\n',mat2str(x(end,1:3),5));
        fig = figure('Visible','off');
        subplot(3,1,1), plot(t,x(:,1),'LineWidth',1.5), grid on, title(['theta_1 - ' kind])
        subplot(3,1,2), plot(t,x(:,2),'LineWidth',1.5), grid on, title('theta_2')
        subplot(3,1,3), plot(t,x(:,3),'LineWidth',1.5), grid on, title('d_3'), xlabel('t (s)')
        if strcmp(getenv('ARMTRACE_PNG'),'1'), print(fig,fullfile(outdir,sprintf('open_%d_%s.png',i,kind)),'-dpng','-r150'); end; savefig(fig,fullfile(outdir,strrep(sprintf('open_%d_%s.png',i,kind),'.png','.fig')));   close(fig);
        if i == 1
            zb = (4.25*(-0.6447) - 1.08*0.0092 + 0.63*0.0566 + 0.51*0.1554)/6.47;  E = zeros(numel(t),1);
            for k = 1:numel(t)
                [Mk,~,~] = ch3p_MCG(x(k,1:3)',x(k,4:6)',0);
                E(k) = 0.5*x(k,4:6)*Mk*x(k,4:6)' - g*6.47*(x(k,3)+zb)*cos(x(k,2));
            end
            fprintf('energy check (zero torque): max(E)-min(E) = %.3e J (should be ~0)\n',max(E)-min(E));
        end
        status.(['s6_' num2str(i)]) = 'ok';
    catch ME
        status.(['s6_' num2str(i)]) = ME.message;  fprintf('SECTION 6.%d FAILED: %s\n',i,ME.message);
    end
end

runs = { 'PD'                 'PD'    1  [pi/4;pi/2;0]  ;
         'PD + gravity'       'PDG'   1  [pi/4;pi/2;0]  ;
         'Feedback lin.'      'FL'    1  [pi/4;pi/2;0]  ;
         'Robust, disturbance' 'ROB'  1  [pi/4;pi/2;0]  ;
         'Robust, actuator gain scaling' 'UNC'  1  [pi/4;pi/2;0]  ;
         'PD tracking'        'PD'    2  [pi/4;pi/2;0]  ;
         'PDG tracking'       'PDG'   2  [pi/4;pi/2;0]  ;
         'FL tracking'        'FL'    3  [pi/4;pi/2;0]  ;
         'Cartesian FL'       'CART'  1  [pi/8;pi/3;0.2] };
summ = [];
for i = 1:size(runs,1)
    try
        nm = runs{i,1};  kind = runs{i,2};  prof = runs{i,3};  xs = [runs{i,4}; 0; 0; 0];
        fprintf('\n==== 7.%d) %s ====\n',i,nm);
        [t,x] = ode45(@(t,x) ch3p_rhs(t,x,kind,prof,P),[0 Tsim],xs,opt);
        n = numel(t);  qr = zeros(n,3);  tau = zeros(n,3);
        for k = 1:n
            if strcmp(kind,'CART'), qr(k,:) = [pi/4 pi/2 0.4]; else, qr(k,:) = ch3p_ref(prof,t(k))'; end
            [M,Cq,G] = ch3p_MCG(x(k,1:3)',x(k,4:6)',0);
            tau(k,:) = ch3p_ctrl(kind,prof,t(k),x(k,:)',P,M,Cq,G)';
        end
        err = qr - x(:,1:3);
        fprintf('final joint error = %s (rad, rad, m)\n',mat2str(err(end,:),4));
        fprintf('max |error| = %s; max |tau| = %s\n',mat2str(max(abs(err)),4),mat2str(max(abs(tau)),4));
        if strcmp(kind,'CART')
            fprintf('final Cartesian error = %s m\n',mat2str((ch3p_fk([pi/4;pi/2;0.4])-ch3p_fk(x(end,1:3)'))',4));
        end
        summ = [summ; i , err(end,:) , max(abs(tau))];
        res.(['run' num2str(i)]).t = t;  res.(['run' num2str(i)]).x = x;  res.(['run' num2str(i)]).tau = tau;  res.(['run' num2str(i)]).err = err;
        fig = figure('Visible','off');
        subplot(3,1,1), plot(t,x(:,1),t,qr(:,1),'--','LineWidth',1.4), grid on, title([nm ' : theta_1 (rad)'])
        subplot(3,1,2), plot(t,x(:,2),t,qr(:,2),'--','LineWidth',1.4), grid on, title('theta_2 (rad)')
        subplot(3,1,3), plot(t,x(:,3),t,qr(:,3),'--','LineWidth',1.4), grid on, title('d_3 (m)'), xlabel('t (s)')
        if strcmp(getenv('ARMTRACE_PNG'),'1'), print(fig,fullfile(outdir,sprintf('run_%d_states.png',i)),'-dpng','-r150'); end; savefig(fig,fullfile(outdir,strrep(sprintf('run_%d_states.png',i),'.png','.fig')));   close(fig);
        fig = figure('Visible','off');
        subplot(2,1,1), plot(t,err,'LineWidth',1.3), grid on, title([nm ' : tracking error']), legend('e_1','e_2','e_3')
        subplot(2,1,2), plot(t,tau,'LineWidth',1.3), grid on, title('control effort'), xlabel('t (s)'), legend('\tau_1','\tau_2','F_3')
        if strcmp(getenv('ARMTRACE_PNG'),'1'), print(fig,fullfile(outdir,sprintf('run_%d_error_torque.png',i)),'-dpng','-r150'); end; savefig(fig,fullfile(outdir,strrep(sprintf('run_%d_error_torque.png',i),'.png','.fig')));   close(fig);
        csvwrite(fullfile(outdir,sprintf('run_%d.csv',i)),[t x tau err]);
        status.(['s7_' num2str(i)]) = 'ok';
    catch ME
        status.(['s7_' num2str(i)]) = ME.message;  fprintf('SECTION 7.%d FAILED: %s\n',i,ME.message);
    end
end

try
    fprintf('\n==== 7b) force control ====\n');
    q0f = [0.3; pi/2; 0.2];  X0f = ch3p_fk(q0f);  xw = X0f(1) + 0.03;
    [tf,xf] = ode45(@(t,x) ch3p_frhs(t,x,X0f,xw),[0 3],[q0f; 0; 0; 0],odeset('RelTol',1e-7,'AbsTol',1e-9,'MaxStep',0.002));
    fe = zeros(numel(tf),1); effort = zeros(numel(tf),3);
    for k = 1:numel(tf), [~,uk,fe(k)] = ch3p_frhs(tf(k),xf(k,:)',X0f,xw); effort(k,:) = uk'; end
    writematrix([tf fe effort xf],fullfile(outdir,'force_control_Bc320.csv'));
    fprintf('Peak absolute effort: %s (Nm,Nm,N)\n',mat2str(max(abs(effort)),6));
    fprintf('final contact force = %.4f N (desired 20); peak force = %.2f N\n',fe(end),max(fe));
    res.force.t = tf;  res.force.fe = fe; res.force.effort = effort; res.force.x = xf;
    fig = figure('Visible','off');  plot(tf,fe,tf,20*ones(size(tf)),'--','LineWidth',1.4), grid on, xlabel('t (s)'), ylabel('force (N)'), legend('contact','desired');
    if strcmp(getenv('ARMTRACE_PNG'),'1'), print(fig,fullfile(outdir,'force_control.png'),'-dpng','-r150'); end; savefig(fig,fullfile(outdir,strrep('force_control.png','.png','.fig')));   close(fig);
    fig = figure('Visible','off'); plot(tf,effort,'LineWidth',1.3); grid on; xlabel('t (s)'); legend('tau1 (Nm)','tau2 (Nm)','F3 (N)'); if strcmp(getenv('ARMTRACE_PNG'),'1'), print(fig,fullfile(outdir,'force_effort.png'),'-dpng','-r150'); end; savefig(fig,fullfile(outdir,'force_effort.fig')); close(fig);
    status.s7b = 'ok';
catch ME
    status.s7b = ME.message;  fprintf('SECTION 7b FAILED: %s\n',ME.message);
end

try
    save(fullfile(outdir,'ch3p_results.mat'),'res','status','summ','Tsim');
catch ME
    fprintf('save failed: %s\n',ME.message);
end
fprintf('\n==== STATUS ====\n');
fn = fieldnames(status);
for i = 1:numel(fn), fprintf('%-8s %s\n',fn{i},status.(fn{i})); end
assert(all(structfun(@(v) strcmp(v,'ok'),status)), 'One or more sections failed; inspect log');
fprintf('\nFinished %s\n',datestr(now));
diary off;
set(0,'DefaultFigureVisible','on');
