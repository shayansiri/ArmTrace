function export_logged(out,prefix)
names=out.who;
for i=1:numel(names)
 v=out.get(names{i});
 if isa(v,'timeseries')
  t=v.Time(:); d=v.Data;
  if size(d,1)==numel(t), d=reshape(d,numel(t),[]);
  elseif size(d,ndims(d))==numel(t), d=reshape(d,[],numel(t)).';
  else, warning('Cannot export %s; retained in MAT',names{i}); continue; end
  writematrix([t,d],[prefix '_' names{i} '.csv']);
 end
end
end
