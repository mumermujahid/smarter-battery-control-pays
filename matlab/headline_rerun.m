cd('D:\Masters Application\Projects\Energy Cost Reduction in Smart Homes Using PV, Battery Storage and Appliance Scheduling under Time-of-Use Tariffs\PV_520kW');
m = 'grid_inv_test_battery'; load_system(m);
stp = [m '/Irradiance (1000)']; P1 = [m '/P1']; P2 = [m '/P2'];
o.A1 = get_param(stp,'Before'); o.A2 = get_param(stp,'After'); o.AT = get_param(stp,'Time'); o.stop = get_param(m,'StopTime');
o.p1 = {get_param(P1,'Time'),get_param(P1,'Before'),get_param(P1,'After')}; o.p2 = {get_param(P2,'Time'),get_param(P2,'Before'),get_param(P2,'After')};
set_param(stp,'Before','1000','After','600','Time','0.5'); set_param(m,'StopTime','1.2');
set_param(P1,'Time','10','Before','0','After','0'); set_param(P2,'Time','10','Before','0','After','0');
errObj = [];
try
  out = sim(m);
  rd = @(s) deal_(s);
  [tp,ppv] = rd(out.get('ppv')); [tv,vdc] = rd(out.get('vdc_bat')); [td,idio] = rd(out.get('idio'));
  ia = out.get('i_abc'); ta = ia.Time(:); xa = squeeze(ia.Data); if size(xa,1) < size(xa,2), xa = xa.'; end
  n = min(numel(tv),numel(td)); pdc = vdc(1:n).*idio(1:n); tdc = td(1:n);
  fprintf('idio: mean %.2f A in 0.3-0.5 s | vdc_bat samples %d, idio samples %d\n', mean(idio(td>=0.3 & td<=0.5)), numel(tv), numel(td));
  for w = [0.3 0.5; 0.9 1.1]'
    a = mean(ppv(tp>=w(1) & tp<=w(2)))/1e3; b = mean(pdc(tdc>=w(1) & tdc<=w(2)))/1e3;
    s = ta >= w(1) & ta <= w(2); y = xa(s,1); N = numel(y); T = N*mean(diff(ta(s))); A = abs(fft(y))/N; ix = @(f) round(f*T)+1;
    f1 = A(ix(50)); k20 = ix(20000); allh = A(ix(50)+1:k20); allh(ix(50)+1:end) = allh(ix(50)+1:end); 
    mask = true(k20,1); mask(1) = false; mask(ix(50)) = false;
    thd20 = 100*sqrt(sum(A(mask).^2))/f1; c5k = 100*A(ix(5000))/f1;
    fprintf('window %.1f-%.1f | PV %.3f kW | DC-link %.3f kW | boost %.2f %% | THD to 20 kHz %.2f %% | 5 kHz %.3f %%\n', w(1), w(2), a, b, 100*b/a, thd20, c5k);
  end
catch errObj
end
set_param(stp,'Before',o.A1,'After',o.A2,'Time',o.AT); set_param(m,'StopTime',o.stop);
set_param(P1,'Time',o.p1{1},'Before',o.p1{2},'After',o.p1{3}); set_param(P2,'Time',o.p2{1},'Before',o.p2{2},'After',o.p2{3});
if ~isempty(errObj), rethrow(errObj); end
disp('done')
function [t,x] = deal_(s)
  if isstruct(s), t = s.time(:); x = squeeze(s.signals(1).values); else, t = s.Time(:); x = squeeze(s.Data); end
  if size(x,1) < size(x,2), x = x.'; end; if size(x,2) > 1, x = x(:,1); end
end