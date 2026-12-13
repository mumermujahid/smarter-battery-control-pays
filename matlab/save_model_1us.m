% save_model_1us.m -- writes grid_inv_test_battery_1us_corrected.slx:
% the model exactly as the paper's main results were produced.
%   * all 11 step parameters and FixedStep at 1 us
%   * MPPT window Nn = 10000 (10 ms at 1 us)
%   * Saturation2 limits 100..1000 V (the corrected battery current loop)
% The ORIGINAL grid_inv_test_battery.slx is NOT modified: this saves a copy
% under a new name. Run it once in the matlab\ folder.
clear; clc;
src = 'grid_inv_test_battery';
dst = 'grid_inv_test_battery_1us_corrected';
if isempty(dir([src '.slx'])), error('%s.slx not found. cd to the matlab folder first.', src); end
copyfile([src '.slx'], [dst '.slx']);
load_system(dst);
closer = onCleanup(@() close_system(dst, 0));

% ---- 1 us on every parameter that holds the step literally ----
blks = find_system(dst,'FollowLinks','on','LookUnderMasks','none','Type','Block'); n = 0;
for k = 1:numel(blks)
    dp = get_param(blks{k},'DialogParameters'); if isempty(dp), continue, end
    for f = fieldnames(dp)'
        try, v = get_param(blks{k},f{1}); catch, continue, end
        if ischar(v) && any(strcmpi(strtrim(v),{'5e-6','5e-06'}))
            set_param(blks{k},f{1},'1e-06'); n = n + 1;
            fprintf('  %-58s %s = 1e-06\n', blks{k}, f{1});
        end
    end
end
set_param(dst,'FixedStep','1e-06');
fprintf('FixedStep = 1e-06 ; %d block parameters changed\n', n);

% ---- MPPT window ----
ch = sfroot().find('-isa','Stateflow.EMChart','Path',[dst '/MPPT Function']);
S0 = ch.Script;
if contains(S0,'Nn = 2000')
    ch.Script = strrep(S0,'Nn = 2000','Nn = 10000'); fprintf('MPPT window Nn 2000 -> 10000\n');
elseif contains(S0,'Nn = 10000'), fprintf('MPPT window already Nn = 10000\n');
else, error('Tracker script contains neither "Nn = 2000" nor "Nn = 10000"; stopping.');
end

% ---- corrected battery current loop ----
fprintf('Saturation2 was Upper %s / Lower %s\n', ...
        get_param([dst '/Saturation2'],'UpperLimit'), get_param([dst '/Saturation2'],'LowerLimit'));
set_param([dst '/Saturation2'],'UpperLimit','1000','LowerLimit','100');
fprintf('Saturation2 now  Upper 1000 / Lower 100\n');

save_system(dst);
fprintf('\nSAVED %s.slx -- this is the model the paper reports.\n', dst);
fprintf('%s.slx is unchanged.\n', src);
