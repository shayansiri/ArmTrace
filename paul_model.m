function [M,Cq,G] = paul_model(theta,thetaDot,mp)
if nargin < 3, mp = 0; end
g = 9.81; d2 = 0.154;
mb  = 6.47 + 1*mp;
mbz = -2.634999 + 0.25*mp;
mby = -0.005832;
Ixx = 2.528 + 0.0625*mp;
Iyy = 2.527 + 0.0625*mp;
Izz = 0.0077 + 0*mp;
I2x = 0.108; I2y = 0.018; I2z = 0.1;
K0  = 0.311176528 + Izz + mb*d2^2 + 2*d2*mby;
theta2 = theta(2); d3 = theta(3);
thDot1 = thetaDot(1); thDot2 = thetaDot(2); d3Dot = thetaDot(3);
s2 = sin(theta2); c2 = cos(theta2);
nuI   = mb*d3^2 + 2*mbz*d3 + Ixx - Izz + I2x - I2z;
dnuI  = 2*(mb*d3 + mbz);
bt = mb*d2 + mby;
aa   = bt*d3 + d2*mbz;
M = [ K0 + nuI*s2^2 , -aa*c2 , -bt*s2;
      -aa*c2 , mb*d3^2 + 2*mbz*d3 + Iyy + I2y , 0;
      -bt*s2 , 0 , mb ];
dM = zeros(3,3,3);
dM(:,:,2) = [ 2*nuI*s2*c2 , aa*s2 , -bt*c2; aa*s2 , 0 , 0; -bt*c2 , 0 , 0 ];
dM(:,:,3) = [ dnuI*s2^2 , -bt*c2 , 0; -bt*c2 , dnuI , 0; 0 , 0 , 0 ];
qd = [thDot1; thDot2; d3Dot];
Cq = zeros(3,1);
for i = 1:3
    for j = 1:3
        for k = 1:3
            Cq(i) = Cq(i) + 0.5*( dM(i,j,k) + dM(i,k,j) - dM(j,k,i) )*qd(j)*qd(k);
        end
    end
end
G = [ 0; g*(mb*d3 + mbz)*s2; -g*mb*c2 ];
end
