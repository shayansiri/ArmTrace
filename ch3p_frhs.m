function [dx,tau,fe] = ch3p_frhs(t,x,X0,xw)
q = x(1:3);  qd = x(4:6);
[M,Cq,G] = ch3p_MCG(q,qd,0);
J = ch3p_J(q);  X = ch3p_fk(q);  Xd = J*qd;
ke = 5000;  fd = 20;  Mc = 5;  Bc = 320;
fe = ke*max(X(1)-xw,0);
k0 = diag([36 49 5])*5;  k1 = 2*sqrt(k0);
ax = -Bc/Mc*Xd(1) + (fd-fe)/Mc;
ay = k1(2,2)*(0-Xd(2)) + k0(2,2)*(X0(2)-X(2));
az = k1(3,3)*(0-Xd(3)) + k0(3,3)*(X0(3)-X(3));
JD = zeros(3);  h = 1e-6;
for k = 1:3
    ek = zeros(3,1);  ek(k) = h;
    JD = JD + ( ch3p_J(q+ek) - ch3p_J(q-ek) )/(2*h)*qd(k);
end
a = J \ ([ax; ay; az] - JD*qd);
tau = M*a + Cq + G + J'*[fe; 0; 0];
dx = [qd; M \ (tau - Cq - G - J'*[fe; 0; 0])];
end
