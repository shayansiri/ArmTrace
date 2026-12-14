function J = ch3p_J(qH)
qH = qH(:);  J = zeros(3);  h = 1e-6;
for i = 1:3
    e = zeros(3,1);  e(i) = h;
    J(:,i) = ( ch3p_fk(qH+e) - ch3p_fk(qH-e) )/(2*h);
end
end
