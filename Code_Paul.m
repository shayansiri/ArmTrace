clc; clear; close all
try, cd(fileparts(mfilename('fullpath'))); catch, end
if ~exist('Paul_output','dir'), mkdir('Paul_output'); end
diary('Paul_output/Code_Paul_log.txt');

syms th1 th2 d3 thDot1 thDot2 d3Dot real
q = [th1; th2; d3];  qd = [thDot1; thDot2; d3Dot];
d2 = 0.154;  EE = 0.25;  g = 9.81;  mp = 0;

c1 = cos(th1); s1 = sin(th1);
c2 = -cos(th2); s2 = sin(th2);
A = cell(1,6);
A{1} = [c1 0 -s1 0; s1 0 c1 0; 0 -1 0 0; 0 0 0 1];
A{2} = [c2 0 s2 0; s2 0 -c2 0; 0 1 0 d2; 0 0 0 1];
A{3} = [1 0 0 0; 0 1 0 0; 0 0 1 d3; 0 0 0 1];
A{4} = [1 0 0 0; 0 0 1 0; 0 -1 0 0; 0 0 0 1];
A{5} = [1 0 0 0; 0 0 -1 0; 0 1 0 0; 0 0 0 1];
A{6} = eye(4);
T = cell(1,6);  T{1} = A{1};
for k = 2:6
    T{k} = simplify(T{k-1}*A{k});
end
disp('Transformation of the end-effector frame (0T6):')
T06 = T{6}
Pee = simplify(T{6}*[0; 0; EE; 1]);
X = Pee(1:3);
disp('End-effector position X(th1,th2,d3):')
X
Xcheck = [cos(th1)*sin(th2)*(d3+EE) - sin(th1)*d2; sin(th1)*sin(th2)*(d3+EE) + cos(th1)*d2; -cos(th2)*(d3+EE)];
disp('X - closed form (symbolic, must be [0;0;0]):')
disp(simplify(X-Xcheck))

Jv = simplify(jacobian(X,q));
Jw = [[0;0;1] , -A{1}(1:3,3) , [0;0;0]];
disp('Linear velocity Jacobian Jv:')
Jv
disp('Angular velocity Jacobian Jw:')
Jw
detJ = simplify(det(Jv));
disp('det(Jv)  (singular when (d3+EE)=0 or sin(th2)=0):')
detJ
JDot = sym(zeros(3,3));
for i = 1:3
    for j = 1:3
        JDot(i,j) = diff(Jv(i,j),th1)*thDot1 + diff(Jv(i,j),th2)*thDot2 + diff(Jv(i,j),d3)*d3Dot;
    end
end
JDot = simplify(JDot);

LK = [ 9.29 0 0.0175 -0.1105 0.276 0.255 0.071;
       5.01 0 -0.1054 0      0.108 0.018 0.100;
       4.25 0 0       -0.6447 2.51 2.51 0.006;
       1.08 0 0.0092 -0.0054 0.002 0.001 0.001;
       0.63 0 0       0.0566 0.003 0.003 0.0004;
       0.51 0 0       0.1554 0.013 0.013 0.0003 ];
Jp = cell(1,6);
for k = 1:6
    m = LK(k,1);  r = LK(k,2:4);  I = LK(k,5:7);
    if k == 6 && mp > 0
        mt = m + mp;  rz = (m*r(3) + mp*EE)/mt;
        I = [I(1)+mp*EE^2 , I(2)+mp*EE^2 , I(3)];  r = [0 0 rz];  m = mt;
    end
    Jk = zeros(4);
    Jk(1,1) = (-I(1)+I(2)+I(3))/2;  Jk(2,2) = (I(1)-I(2)+I(3))/2;  Jk(3,3) = (I(1)+I(2)-I(3))/2;
    Jk(1:3,4) = m*r(:);  Jk(4,1:3) = m*r(:).';  Jk(4,4) = m;
    Jp{k} = Jk;
end
U = cell(6,3);
for p = 1:6
    for i = 1:3
        U{p,i} = diff(T{p},q(i));
    end
end
M = sym(zeros(3,3));  G = sym(zeros(3,1));
for p = 1:6
    fm = Jp{p}(:,4);
    for i = 1:3
        G(i) = G(i) + g*( U{p,i}(3,:)*fm );
        for j = 1:3
            M(i,j) = M(i,j) + trace( U{p,j}*Jp{p}*U{p,i}.' );
        end
    end
end
M = simplify(M);  G = simplify(G);
disp('Mass matrix M(q):')
M
disp('Gravity vector G(q):')
G

th = [th1 th2 d3];
c = sym(zeros(3,3,3));
for k = 1:3
    for j = 1:3
        for i = 1:3
            c(i,j,k) = 0.5*( diff(M(k,j),th(i)) + diff(M(k,i),th(j)) - diff(M(i,j),th(k)) );
        end
    end
end
C = sym(zeros(3,3));
for k = 1:3
    for j = 1:3
        for i = 1:3
            C(k,j) = C(k,j) + c(i,j,k)*qd(i);
        end
    end
end
C = simplify(C);
disp('Coriolis/centrifugal matrix C(q,qd):')
C
fM = matlabFunction(M,'Vars',{th1,th2,d3});
fG = matlabFunction(G,'Vars',{th1,th2,d3});
fC = matlabFunction(C,'Vars',{th1,th2,d3,thDot1,thDot2,d3Dot});

try
    MDot = sym(zeros(3,3));
    for i = 1:3
        for j = 1:3
            MDot(i,j) = diff(M(i,j),th1)*thDot1 + diff(M(i,j),th2)*thDot2 + diff(M(i,j),d3)*d3Dot;
        end
    end
    AA = simplify(MDot - 2*C);
    disp('(MDot - 2C) + (MDot - 2C)'' (must be the zero matrix):')
    disp(simplify(AA + AA.'))
catch ME
    disp(['Skew-symmetry check failed: ' ME.message]);
end

try
    Jinv = inv(Jv);
    Mx = Jinv.'*M*Jinv;
    Vx = Jinv.'*(C*qd - M*Jinv*JDot*qd);
    Gx = Jinv.'*G;
    fMx = matlabFunction(Mx,'Vars',{th1,th2,d3});
    fVx = matlabFunction(Vx,'Vars',{th1,th2,d3,thDot1,thDot2,d3Dot});
    fGx = matlabFunction(Gx,'Vars',{th1,th2,d3});
    disp('Cartesian-space terms at (th1,th2,d3) = (pi/4, pi/3, 0.2), qd = [0.1;-0.2;0.05]:')
    Mx_n = fMx(pi/4,pi/3,0.2)
    Vx_n = fVx(pi/4,pi/3,0.2,0.1,-0.2,0.05)
    Gx_n = fGx(pi/4,pi/3,0.2)
catch ME
    disp(['Cartesian-space terms failed: ' ME.message]);
end

rng(1);  e1 = 0;  e2 = 0;  e3 = 0;
for n = 1:20
    qq = [4*rand-2; 0.3+2.5*rand; 0.8*rand];  qv = 2*rand(3,1)-1;
    [Mn,Cqn,Gn] = paul_model(qq,qv,0);
    e1 = max(e1, max(max(abs(fM(qq(1),qq(2),qq(3)) - Mn))));
    e2 = max(e2, max(abs(fC(qq(1),qq(2),qq(3),qv(1),qv(2),qv(3))*qv - Cqn)));
    e3 = max(e3, max(abs(fG(qq(1),qq(2),qq(3)) - Gn)));
end
assert(max([e1 e2 e3])<1e-6,'Symbolic/numeric mismatch');
fprintf('max |M_sym - M_block| = %.2e ,  max |C_sym*qd - Cq_block| = %.2e ,  max |G_sym - G_block| = %.2e  (all must be < 1e-6)\n',e1,e2,e3);
try
    save('Paul_output/Paul_symbolic.mat','X','Jv','Jw','JDot','M','C','G','detJ');
catch ME
    rethrow(ME)
end

clearvars
for Case = 1:3
    try
        out = sim('Dynamic_3DOF_Stanford_Paul.slx',10);
        save(sprintf('Paul_output/Open_loop_Case%d.mat',Case),'out');
        t = out.tout;
        figure; subplot(3,1,1); plot(t,out.theta1.Data,'LineWidth',1.5); title('\theta_1 (rad)'); grid on
        subplot(3,1,2); plot(t,out.theta2.Data,'LineWidth',1.5); title('\theta_2 (rad)'); grid on
        subplot(3,1,3); plot(t,out.d3.Data,'LineWidth',1.5); title('d_3 (m)'); grid on
        if strcmp(getenv('ARMTRACE_PNG'),'1'), saveas(gcf,sprintf('Paul_output/Open_loop_Case%d.png',Case)); end;
        savefig(gcf,sprintf('Paul_output/Open_loop_Case%d.fig',Case));
        export_logged(out,sprintf('Paul_output/Open_loop_Case%d',Case));
    catch ME
        fprintf('Open loop, case %d FAILED: %s\n',Case,ME.message);
    end
end

runs = { 'Control_PD_Paul'                           , 20 , 'PD, fixed reference';
         'Control_PD_Tracking_Paul'                  , 40 , 'PD, time-varying reference';
         'Control_PDGravity_Paul'                    , 40 , 'PD + gravity, fixed reference';
         'Control_PDGravity_Tracking_Paul'           , 40 , 'PD + gravity, time-varying reference';
         'Control_FeedbackLinearization_Paul'        , 40 , 'Feedback linearization, fixed reference';
         'Control_FeedbackLinearization_tracking_Paul', 40 , 'Feedback linearization, time-varying reference';
         'Control_Robust_Disturbance_Paul'           , 40 , 'Robust control, disturbance rejection';
         'Control_Robust_ParameterUncertainty_Paul'  , 40 , 'Robust control, parametric uncertainty';
         'Control_Cartesian_Paul'                    , 20 , 'Cartesian-space control' };
k0 = diag([50,50,50])*20;  k1 = 1*sqrt(k0);
A  = [zeros(3,3) , eye(3); -k0 , -k1];  B = [zeros(3,3); eye(3)];  Q = eye(6);
P  = lyap(A',Q);
for r = 1:size(runs,1)
    name = runs{r,1};
    if strcmp(name,'Control_Robust_ParameterUncertainty_Paul')
        k0 = diag([50,50,150])*20;  k1 = 1*sqrt(k0);
        A = [zeros(3,3) , eye(3); -k0 , -k1];  P = lyap(A',Q);
    end
    try
        out = sim([name '.slx'],runs{r,2});
        save(['Paul_output/' name '.mat'],'out');
        export_logged(out,['Paul_output/' name]);
        t = out.tout;
        figure('Name',runs{r,3});
        if strcmp(name,'Control_Cartesian_Paul')
            Xs = squeeze(out.X.Data); if size(Xs,1) ~= numel(t), Xs = Xs.'; end
            subplot(3,1,1); plot(t,Xs(:,1),'LineWidth',1.5); hold on; plot(t,out.x_d.Data,'--','LineWidth',1.5); title('x (m)'); grid on
            subplot(3,1,2); plot(t,Xs(:,2),'LineWidth',1.5); hold on; plot(t,out.y_d.Data,'--','LineWidth',1.5); title('y (m)'); grid on
            subplot(3,1,3); plot(t,Xs(:,3),'LineWidth',1.5); hold on; plot(t,out.z_d.Data,'--','LineWidth',1.5); title('z (m)'); grid on
        else
            Y  = {out.theta1.Data , out.theta2.Data , out.d3.Data};
            Yd = {out.theta1_d.Data , out.theta2_d.Data , out.d3_d.Data};
            ttl = {'\theta_1 (rad)','\theta_2 (rad)','d_3 (m)'};
            for k = 1:3
                subplot(3,2,2*k-1); plot(t,Y{k},'LineWidth',1.5); hold on; plot(t,Yd{k},'--','LineWidth',1.5); title(ttl{k}); grid on
                subplot(3,2,2*k)  ; plot(t,Yd{k}-Y{k},'LineWidth',1.5); title(['Tracking error of ' ttl{k}]); grid on
            end
        end
        if strcmp(getenv('ARMTRACE_PNG'),'1'), saveas(gcf,['Paul_output/' name '.png']); end;
        savefig(gcf,['Paul_output/' name '.fig']);
        fprintf('%-45s OK\n',name);
    catch ME
        fprintf('%-45s FAILED: %s\n',name,ME.message);
    end
end
diary off
