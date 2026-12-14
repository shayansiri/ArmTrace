function [M,Cq,G] = ch3p_MCG(qH,qdH,mp)
qH = qH(:); qdH = qdH(:);
S  = diag([1 -1 1]);
q  = [qH(1); pi-qH(2); qH(3)];
qd = [qdH(1); -qdH(2); qdH(3)];
J  = ch3p_pseudo(mp);
M0 = ch3p_inertia(q,J);
G0 = ch3p_gravity(q,J);
h = 1e-6;  dM = cell(1,3);  dM{1} = zeros(3);
for k = 2:3
    e = zeros(3,1);  e(k) = h;
    dM{k} = ( ch3p_inertia(q+e,J) - ch3p_inertia(q-e,J) ) / (2*h);
end
Cq0 = zeros(3,1);
for i = 1:3
    for j = 1:3
        for k = 1:3
            Cq0(i) = Cq0(i) + 0.5*( dM{k}(i,j) + dM{j}(i,k) - dM{i}(j,k) )*qd(j)*qd(k);
        end
    end
end
M  = S*M0*S;  Cq = S*Cq0;  G = S*G0;
end

function J = ch3p_pseudo(mp)
LK = [ 9.29 0 0.0175 -0.1105 0.276 0.255 0.071;
       5.01 0 -0.1054 0      0.108 0.018 0.100;
       4.25 0 0       -0.6447 2.51 2.51 0.006;
       1.08 0 0.0092 -0.0054 0.002 0.001 0.001;
       0.63 0 0       0.0566 0.003 0.003 0.0004;
       0.51 0 0       0.1554 0.013 0.013 0.0003 ];
EE = 0.25;
J = cell(1,6);
for k = 1:6
    m = LK(k,1);  r = LK(k,2:4);  I = LK(k,5:7);
    if k == 6 && mp > 0
        mt = m + mp;  rz = (m*r(3) + mp*EE)/mt;
        I = [I(1)+mp*EE^2 , I(2)+mp*EE^2 , I(3)];  r = [0 0 rz];  m = mt;
    end
    xx = I(1); yy = I(2); zz = I(3);
    Jk = zeros(4);
    Jk(1,1) = (-xx+yy+zz)/2;  Jk(2,2) = (xx-yy+zz)/2;  Jk(3,3) = (xx+yy-zz)/2;
    Jk(1,4) = m*r(1);  Jk(2,4) = m*r(2);  Jk(3,4) = m*r(3);
    Jk(4,1) = Jk(1,4); Jk(4,2) = Jk(2,4); Jk(4,3) = Jk(3,4);  Jk(4,4) = m;
    J{k} = Jk;
end
end

function [A,T] = ch3p_chain(q)
d2 = 0.154;
c1 = cos(q(1)); s1 = sin(q(1)); c2 = cos(q(2)); s2 = sin(q(2));
A = cell(1,6);
A{1} = [c1 0 -s1 0; s1 0 c1 0; 0 -1 0 0; 0 0 0 1];
A{2} = [c2 0 s2 0; s2 0 -c2 0; 0 1 0 d2; 0 0 0 1];
A{3} = [1 0 0 0; 0 1 0 0; 0 0 1 q(3); 0 0 0 1];
A{4} = [1 0 0 0; 0 0 1 0; 0 -1 0 0; 0 0 0 1];
A{5} = [1 0 0 0; 0 0 -1 0; 0 1 0 0; 0 0 0 1];
A{6} = eye(4);
T = cell(1,7);  T{1} = eye(4);
for k = 1:6, T{k+1} = T{k}*A{k}; end
end

function Up = ch3p_Uall(q)
[A,T] = ch3p_chain(q);
Qr = [0 -1 0 0; 1 0 0 0; 0 0 0 0; 0 0 0 0];
Qp = [0 0 0 0; 0 0 0 0; 0 0 0 1; 0 0 0 0];
Up = cell(6,3);
for p = 1:6
    for i = 1:3
        if i > p
            Up{p,i} = zeros(4);
        else
            if i < 3, X = T{i}*Qr; else, X = T{i}*Qp; end
            for k = i:p, X = X*A{k}; end
            Up{p,i} = X;
        end
    end
end
end

function M = ch3p_inertia(q,J)
Up = ch3p_Uall(q);
M = zeros(3);
for p = 1:6
    for i = 1:3
        for j = 1:3
            M(i,j) = M(i,j) + trace( Up{p,j}*J{p}*Up{p,i}' );
        end
    end
end
end

function G = ch3p_gravity(q,J)
g = 9.81;  G = zeros(3,1);
Up = ch3p_Uall(q);
for p = 1:6
    fm = [J{p}(1,4); J{p}(2,4); J{p}(3,4); J{p}(4,4)];
    for i = 1:3
        G(i) = G(i) + g*( Up{p,i}(3,:)*fm );
    end
end
end
