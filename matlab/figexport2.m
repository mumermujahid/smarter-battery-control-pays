cd('D:\Masters Application\Projects\Energy Cost Reduction in Smart Homes Using PV, Battery Storage and Appliance Scheduling under Time-of-Use Tariffs\PV_520kW');
m = 'grid_inv_test_battery'; load_system(m);
L = {'Irradiance (1000)','Before'; 'Irradiance (1000)','After'; 'Irradiance (1000)','Time'; 'P1','Time'; 'P1','Before'; 'P1','After'; 'P2','Time'; 'P2','Before'; 'P2','After'};
v = cell(1,size(L,1)); for k = 1:size(L,1), v{k} = get_param([m '/' L{k,1}],L{k,2}); end, stop0 = get_param(m,'StopTime');
errObj = [];
try
  % ---- run 1: 1000 -> 600 W/m2 at 0.5 s (Fig. 5 and Fig. 6b)
  set_param([m '/Irradiance (1000)'],'Before','1000','After','600','Time','0.5'); set_param(m,'StopTime','1.2');
  set_param([m '/P1'],'After','0'); set_param([m '/P2'],'After','0');
  out = sim(m); tt = (0:1e-4:1.2)';
  [tp,ppv] = sg(out.get('ppv')); [tv,vdc] = sg(out.get('vdc_bat')); [tq,vpv] = sg(out.get('vpv'));
  idq = out.get('idq'); vdq = out.get('vdq'); tg = idq.Time(:); idm = squeeze(idq.Data); vdm = squeeze(vdq.Data);
  if size(idm,1)==2 && size(idm,2)~=2, idm = idm.'; vdm = vdm.'; end
  pg = -1.5*(vdm(:,1).*idm(:,1) + vdm(:,2).*idm(:,2));
  T = table(tt, itp(tp,movmean(ppv,200),tt), itp(tg,movmean(pg,200),tt), itp(tv,vdc,tt), itp(tq,movmean(vpv,200),tt), itp(tg,movmean(-idm(:,1),20),tt), itp(tg,movmean(idm(:,2),20),tt), ...
            'VariableNames',{'t','ppv_W','pgrid_W','vdc_V','vpv_V','id_A','iq_A'});
  writetable(T,'figdata2_fig5.txt','FileType','text','Delimiter',',');
  % ---- run 2: battery test at 300 W/m2 (original P1/P2)
  set_param([m '/Irradiance (1000)'],'Before','300','After','300'); set_param(m,'StopTime','1.0');
  set_param([m '/P1'],'Time',v{4},'Before',v{5},'After',v{6}); set_param([m '/P2'],'Time',v{7},'Before',v{8},'After',v{9});
  out = sim(m); tt = (0:1e-4:1.0)';
  [tp,ppv] = sg(out.get('ppv')); [ti,ib] = sg(out.get('ibat')); [tv,vdc] = sg(out.get('vdc_bat'));
  idq = out.get('idq'); vdq = out.get('vdq'); tg = idq.Time(:); idm = squeeze(idq.Data); vdm = squeeze(vdq.Data);
  if size(idm,1)==2 && size(idm,2)~=2, idm = idm.'; vdm = vdm.'; end
  pg = -1.5*(vdm(:,1).*idm(:,1) + vdm(:,2).*idm(:,2));
  T = table(tt, itp(ti,movmean(ib,40),tt), itp(ti,ib,tt), itp(tv,vdc,tt), itp(tg,movmean(pg,200),tt), itp(tp,movmean(ppv,200),tt), ...
            'VariableNames',{'t','ibat_avg_A','ibat_sample_A','vdc_V','pgrid_W','ppv_W'});
  writetable(T,'figdata2_battery.txt','FileType','text','Delimiter',',');
  disp('wrote figdata2_fig5.txt and figdata2_battery.txt')
catch errObj
end
for k = 1:size(L,1), set_param([m '/' L{k,1}],L{k,2},v{k}); end, set_param(m,'StopTime',stop0);
if ~isempty(errObj), rethrow(errObj); end
function [t,x] = sg(s)
  if isstruct(s), t = s.time(:); x = squeeze(s.signals(1).values); else, t = s.Time(:); x = squeeze(s.Data); end
  if size(x,1) < size(x,2), x = x.'; end
  if size(x,2) > 1, x = x(:,1); end
end
function y = itp(t,x,tt), [t,iu] = unique(t); y = interp1(t,x(iu),tt,'linear','extrap'); end