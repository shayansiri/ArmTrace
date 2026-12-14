function [qr,qrd,qrdd] = ch3p_ref(prof,t)
switch prof
 case 1
    qr = [pi/2; pi/4; 0.2];  qrd = zeros(3,1);  qrdd = zeros(3,1);
 case 2
    qr = [0.5*sin(t); pi/4; 0.2];  qrd = [0.5*cos(t); 0; 0];  qrdd = [-0.5*sin(t); 0; 0];
 case 3
    qr = [0.5*sin(2*t); pi/4; 0.2*sin(2*t)];
    qrd = [cos(2*t); 0; 0.4*cos(2*t)];  qrdd = [-2*sin(2*t); 0; -0.8*sin(2*t)];
 otherwise
    error('unknown profile');
end
end
