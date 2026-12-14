if ~exist('Paul_output','dir'), mkdir('Paul_output'); end
name='Control_3DOF_Stanford_Paul';
load_system(name); out=sim(name);
save('Paul_output/Control_3DOF_Stanford_Paul.mat','out');
export_logged(out,'Paul_output/Control_3DOF_Stanford_Paul');
