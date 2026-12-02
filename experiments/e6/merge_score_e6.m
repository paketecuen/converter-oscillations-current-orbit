function merge_score_e6(outdir)
% Merge the batch-1 windows with the E6b event-record windows and score the union.
here = fileparts(mfilename('fullpath')); addpath(here);
A = readtable(fullfile(outdir, 'E6_windows_batch1.csv'), 'TextType', 'char'); B = readtable(fullfile(outdir, 'E6_windows_e6b.csv'), 'TextType', 'char');
T = [A; B]; writetable(T, fullfile(outdir, 'E6_windows_all.csv'));
fprintf('merged: %d + %d = %d rows\n', height(A), height(B), height(T));
score_e6(fullfile(outdir, 'E6_windows_all.csv'), outdir);
end
