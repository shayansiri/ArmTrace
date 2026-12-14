function check_python_reference
p = fileparts(mfilename('fullpath'));
A = readmatrix(fullfile(p,'python_reference.csv'),'NumHeaderLines',1);
e = zeros(size(A,1),4);
for i=1:size(A,1)
 r=A(i,:); [M,b,g]=paul_model(r(2:4)',r(5:7)',r(1));
 u=M*r(8:10)'+b+g;
 e(i,:)=[max(abs(reshape(M.',1,9)-r(11:19))),max(abs(b'-r(20:22))),max(abs(g'-r(23:25))),max(abs(u'-r(26:28)))];
end
out=fullfile(p,'Paul_output'); if ~exist(out,'dir'), mkdir(out); end
writematrix(e,fullfile(out,'python_comparison_errors.csv'));
fprintf('Max errors M,Cq,G,U: %.12g %.12g %.12g %.12g\n',max(e,[],1));
assert(all(max(e,[],1)<1e-6),'Python reference mismatch');
end
