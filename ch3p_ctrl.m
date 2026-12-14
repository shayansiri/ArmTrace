function tau = ch3p_ctrl(kind,prof,t,x,P,M,Cq,G)
q = x(1:3);  qd = x(4:6);
[qr,qrd,qrdd] = ch3p_ref(prof,t);
e = qr-q;  ed = qrd-qd;
switch kind
 case 'ZERO'
    tau = zeros(3,1);
 case 'GRAV'
    tau = G;
 case 'GRAVSIN'
    tau = G + [0; 0; 20*cos(2*pi*t)];
 case 'PD'
    kp = diag([36 49 5])*5;  kd = 2*sqrt(kp);
    tau = kp*e + kd*ed;
 case 'PDG'
    kp = diag([36 49 5])*5;  kd = 2*sqrt(kp);
    tau = kp*e + kd*ed + G;
 case 'FL'
    k0 = diag([36 49 5])*5;  k1 = 2*sqrt(k0);
    a = k0*e + k1*ed + qrdd;
    tau = M*a + Cq + G;
 case {'ROB','UNC'}
    if strcmp(kind,'ROB'), k0 = diag([50 50 50])*20; else, k0 = diag([50 50 150])*20; end
    k1 = sqrt(k0);
    persistent PR PU
    if strcmp(kind,'ROB'), Pc = PR; else, Pc = PU; end
    if isempty(Pc)
        A = [zeros(3) eye(3); -k0 -k1];
        Pc = reshape(-(kron(eye(6),A') + kron(A',eye(6))) \ reshape(eye(6),[],1),6,6);
        Pc = (Pc+Pc')/2;
        if strcmp(kind,'ROB'), PR = Pc; else, PU = Pc; end
    end
    w = [zeros(3) eye(3)]*Pc*[e; ed];
    N = norm(w);
    if strcmp(kind,'ROB'), rho = 1.5*norm(M\[15; 15; 0]); else, rho = 15; end
    if N > 1, Da = rho*w/N; else, Da = rho*w; end
    a = k0*e + k1*ed + qrdd + Da;
    if strcmp(kind,'ROB'), tau = M*a + Cq + G; else, tau = 0.8*(M*a + Cq + G); end
 case 'CART'
    k0 = diag([36 49 5])*5;  k1 = 2*sqrt(k0);
    Jm = ch3p_J(q);  JD = zeros(3);  h = 1e-6;
    for k = 1:3
        ek = zeros(3,1);  ek(k) = h;
        JD = JD + ( ch3p_J(q+ek) - ch3p_J(q-ek) )/(2*h)*qd(k);
    end
    Xr = ch3p_fk([pi/4; pi/2; 0.4]);
    aX = k1*(0 - Jm*qd) + k0*(Xr - ch3p_fk(q));
    a = Jm \ (aX - JD*qd);
    tau = M*a + Cq + G;
 otherwise
    error('unknown controller %s',kind);
end
end
