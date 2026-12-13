% inspect_model.m - prints everything needed to write the loss-map and port-energy scripts.
% IT CHANGES NOTHING: no parameter is written, the model is closed without saving.
% Run it, then paste the whole Command Window output back.
clear; clc;

%% ===================== CONFIG =====================
cfg.model = 'grid_inv_test_battery';   % name only, no .slx
cfg.dir   = 'D:\Papers\01_ToU Paper\Matlab Data';                       % leave empty to use the current folder,
                                       % or e.g. 'D:\Papers\smarter-battery-control-pays\matlab'
%% ==================================================

if ~isempty(cfg.dir), cd(cfg.dir); end
m = cfg.model;
if isempty(dir([m '.slx'])) && isempty(dir([m '.mdl']))
    fprintf('%s not found in %s\n\n.slx files here:\n', m, pwd);
    f = dir('*.slx'); for k = 1:numel(f), fprintf('   %s\n', f(k).name); end
    error('cd to the folder that holds %s.slx, or set cfg.dir, then run again.', m);
end
fprintf('Folder : %s\nModel  : %s\n\n', pwd, m);
load_system(m);
closer = onCleanup(@() close_system(m,0));     % close WITHOUT saving, whatever happens

fprintf('=== SOLVER ===\n');
for p = {'SolverType','Solver','FixedStep','StopTime','StartTime'}
    fprintf('%-12s : %s\n', p{1}, get_param(m,p{1}));
end

fprintf('\n=== PARAMETERS HOLDING A LITERAL STEP (SampleTime / Ts) ===\n');
all = find_system(m,'LookUnderMasks','all','FollowLinks','on','Type','Block');
for k = 1:numel(all)
    for p = {'SampleTime','Ts'}
        try
            v = get_param(all{k},p{1});
            if ischar(v) && ~isempty(v) && ~strcmp(v,'-1') && ~strcmp(v,'inf')
                fprintf('%-62s %s = %s\n', strrep(all{k},newline,' '), p{1}, v);
            end
        catch, end
    end
end

fprintf('\n=== CONSTANT BLOCKS (path | value) ===\n');
b = find_system(m,'LookUnderMasks','all','FollowLinks','on','BlockType','Constant');
for k = 1:numel(b)
    try, v = get_param(b{k},'Value'); catch, v = '?'; end
    fprintf('%s | %s\n', strrep(b{k},newline,' '), v);
end

fprintf('\n=== STEP BLOCKS (path | Time | Before | After) ===\n');
b = find_system(m,'LookUnderMasks','all','FollowLinks','on','BlockType','Step');
for k = 1:numel(b)
    fprintf('%s | %s | %s | %s\n', strrep(b{k},newline,' '), ...
        get_param(b{k},'Time'), get_param(b{k},'Before'), get_param(b{k},'After'));
end
if isempty(b), fprintf('(none)\n'); end

fprintf('\n=== TO WORKSPACE (path | variable | format | sample time) ===\n');
b = find_system(m,'LookUnderMasks','all','FollowLinks','on','BlockType','ToWorkspace');
for k = 1:numel(b)
    try, st = get_param(b{k},'SampleTime'); catch, st = '?'; end
    fprintf('%-52s | %-12s | %-22s | %s\n', strrep(b{k},newline,' '), ...
        get_param(b{k},'VariableName'), get_param(b{k},'SaveFormat'), st);
end
if isempty(b), fprintf('(none)\n'); end

fprintf('\n=== BLOCKS WHOSE NAME LOOKS LIKE IRRADIANCE / BATTERY POWER ===\n');
b = find_system(m,'LookUnderMasks','all','FollowLinks','on','RegExp','on', ...
                'Name','(?i)(irrad|^G$|G_|sun|pref|p_ref|pbat|p_bat|batt)');
for k = 1:numel(b)
    try, bt = get_param(b{k},'BlockType'); catch, bt = '?'; end
    fprintf('%-62s [%s]\n', strrep(b{k},newline,' '), bt);
end
if isempty(b), fprintf('(none)\n'); end

fprintf('\n=== MATLAB FUNCTION / CHART BLOCKS (the MPPT tracker) ===\n');
for t = {'SubSystem','S-Function'}
    b = find_system(m,'LookUnderMasks','all','FollowLinks','on','BlockType',t{1});
    for k = 1:numel(b)
        try
            if ~isempty(get_param(b{k},'SFBlockType'))
                fprintf('%-62s %s\n', strrep(b{k},newline,' '), get_param(b{k},'SFBlockType'));
            end
        catch, end
    end
end

fprintf('\n=== PWM GENERATORS ===\n');
b = find_system(m,'LookUnderMasks','all','FollowLinks','on','RegExp','on','Name','(?i)pwm');
for k = 1:numel(b)
    s = strrep(b{k},newline,' ');
    try, ts = get_param(b{k},'Ts'); catch, ts = '-'; end
    try, fsw = get_param(b{k},'Fsw'); catch, fsw = '-'; end
    fprintf('%-58s Ts = %-10s Fsw = %s\n', s, ts, fsw);
end

fprintf('\n=== TOP-LEVEL BLOCKS ===\n');
b = find_system(m,'SearchDepth',1,'Type','Block');
for k = 1:numel(b), fprintf('%s\n', strrep(b{k},newline,' ')); end

fprintf('\nDONE - the model was NOT saved. Paste everything above.\n');
