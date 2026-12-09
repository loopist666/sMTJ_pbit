function [As, Cc] = s8_reanalyze(metaFiles, outRoot)
%S8_REANALYZE  Offline re-analysis of stage 8 runs from their meta JSON files.
%   [As, Cc] = S8_REANALYZE(metaFiles, outRoot): for every meta JSON written
%   by pbit_r4c5_stage8.m (cell of paths, in run order), S8_ANALYZE of its
%   run_dir into outRoot/<tag>, then S8_COMPARE of all runs into
%   outRoot/compare (>= 2 runs). Prints the A8 / C8 lines and the PNG paths.
%   Reads finished run data only (no instrument access).
if ischar(metaFiles) || isstring(metaFiles); metaFiles = cellstr(metaFiles); end
if ~exist(outRoot, 'dir'); mkdir(outRoot); end
As = cell(numel(metaFiles), 1);
for r = 1:numel(metaFiles)
    M = jsondecode(fileread(metaFiles{r}));
    tag = char(M.tag);
    As{r} = s8_analyze(char(M.run_dir), M, fullfile(outRoot, tag));
    for j = 1:numel(As{r}.lines)
        fprintf('A8 %s %s\n', tag, As{r}.lines{j});
    end
    fprintf('PNG %s\n', As{r}.png);
end
Cc = [];
if numel(As) >= 2
    Cc = s8_compare(As, fullfile(outRoot, 'compare'));
    fprintf('%s\n', Cc.lines{:});
    fprintf('PNG %s\n', Cc.png);
end
end
