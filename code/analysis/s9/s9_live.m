function s9_live(logFile, tag)
%S9_LIVE  Live per-cycle view of a Stage 9 run from its log only.
%
%   S9_LIVE(logFile, tag) reads the "pbit phase N check: ... read R = ..."
%   lines that the kit logs after every check of run TAG ('9a' or '9a2'),
%   maps every check to its cycle, type, segment and bias (the plan layout of
%   pbit_r4c5_stage9.m: one check, then a check after every hold), and prints
%   one line per cycle: R_start, first / last RESET read, fallback reads, R0,
%   the SET reads relative to R0, the largest single-step read drop, V_rd
%   (first SET read <= 0.65 x R0) and the final read. Raw CSV files are not
%   read, so it is safe while the run is in progress.

txt = fileread(logFile);
L = regexp(txt, '\r?\n', 'split');
iS = find(startsWith(L, ['STAGE9 run ' tag ' ']), 1, 'last');
if isempty(iS)
    fprintf('LIVE %s: run not started yet\n', tag);
    return;
end
tok = regexp(L{iS}, 'order ([A-D]+)', 'tokens', 'once');
order = tok{1};
iE = numel(L);
for k = iS + 1:numel(L)
    if startsWith(L{k}, 'STAGE9 run ') || startsWith(L{k}, ['RESULT ' tag ' status'])
        iE = k;
        break;
    end
end
pat = 'pbit phase (\d+) check: (\w+) \(contact R = ([\d.eE+-]+) Ohm, read R = ([\d.eE+-]+) Ohm\)';
ph = zeros(0, 1);
rd = zeros(0, 1);
for k = iS:iE
    t = regexp(L{k}, pat, 'tokens', 'once');
    if ~isempty(t)
        ph(end + 1, 1) = str2double(t{1}); %#ok<AGROW>
        rd(end + 1, 1) = str2double(t{4}); %#ok<AGROW>
    end
end
read = nan(1, 2000);
read(ph) = rd;

% plan layout (same as pbit_r4c5_stage9.m)
rst = [repelem([-0.90 -0.98 -1.06 -1.10 -1.14 -1.18 -1.22 -1.26 -1.30], 4), repelem([-1.10 -0.98], 4)];
rfast = [-1.30 -1.30 -1.30];
sst = repelem(0.90:0.05:1.30, 4);
sramp = [0.90:0.02:1.20, 1.25, 1.30];
nCyc = numel(order);
fprintf('LIVE %s: order %s, last check phase %d, %d checks logged\n', tag, order, max([ph; 0]), numel(ph));
j = 0;                                  % hold counter; check of hold j is phase 1 + 2 j
for c = 1:nCyc
    ty = order(c);
    stairR = any(ty == 'AC');
    stairS = any(ty == 'AB');
    if stairR; vR = rst; else; vR = rfast; end
    if stairS; vS = sst; else; vS = sramp; end
    j0 = j;
    jR = j0 + (1:numel(vR));
    j0r = jR(end) + 1;
    jS = j0r + (1:numel(vS));
    j1r = jS(end) + 1;
    j = j1r;
    rStart = read(1 + 2 * j0);
    if isnan(read(1 + 2 * (j0 + 1)))
        break;                          % cycle not started
    end
    rR = read(1 + 2 * jR);
    r0 = read(1 + 2 * j0r);
    rS = read(1 + 2 * jS);
    r1 = read(1 + 2 * j1r);
    if stairR
        mainR = rR(1:36);
        fb = rR(37:44);
        fbTxt = sprintf(', fallback %.1f / %.1f', fb(4), fb(8));
    else
        mainR = rR;
        fbTxt = '';
    end
    lastMain = mainR(find(~isnan(mainR), 1, 'last'));
    if isempty(lastMain); lastMain = NaN; end
    txtS = '';
    if isfinite(r0) && any(~isnan(rS))
        rr = rS / r0;
        prev = [r0, rS(1:end - 1)];
        st = rS ./ prev;
        [mn, km] = min(st);
        ird = find(rr <= 0.65, 1);
        if isempty(ird); vrd = 'none'; else; vrd = sprintf('%+.2f V #%d', vS(ird), local_rep(vS, ird)); end
        kLast = find(~isnan(rS), 1, 'last');
        txtS = char(sprintf(['; SET dip1 %.3f, min r/R0 %.3f, biggest step x%.3f at %+.2f V #%d, ' ...
            'V_rd %s, last SET read %.1f (%d of %d holds)'], rr(1), min(rr), mn, vS(km), ...
            local_rep(vS, km), vrd, rS(kLast), kLast, numel(vS)));
    end
    fprintf('LIVE %s CYC %d (%s): R_start %.1f, RESET %.1f -> %.1f%s, R0 %.1f%s, final %.1f\n', ...
        tag, c, ty, rStart, rR(1), lastMain, fbTxt, r0, txtS, r1);
end
end

function n = local_rep(v, k)
% Repeat number of hold k within its bias level.
n = 1;
while k - n >= 1 && abs(v(k - n) - v(k)) < 1e-9
    n = n + 1;
end
end
