function dx = ch3p_rhs(t,x,kind,prof,P)
q = x(1:3);  qd = x(4:6);
[M,Cq,G] = ch3p_MCG(q,qd,0);
tau = ch3p_ctrl(kind,prof,t,x,P,M,Cq,G);
dist = zeros(3,1);
if strcmp(kind,'ROB'), dist = [15; 15; 0]; end
dx = [qd; M \ (tau - Cq - G + dist)];
end
