function s10_live(logFile, tag)
%S10_LIVE  Live per-unit view of a Stage 10 run from its log only.
%   S10_LIVE(logFile, tag) reads the "pbit phase N check: ... read R = ..."
%   lines that the kit logs after every check of run TAG, maps every check to
%   its unit (the plan layout of pbit_r4c5_stage10.m with the default
%   settings; the unit sequence is taken from the "STAGE10 run" line) and
%   prints one line per unit: probe P -> R0, onset V_on (read <= 0.85 x R0),
%   V_rd (<= 0.65 x R0), the last ramp read and the final read; down-write D
%   -> the reads after the SET holds; up-write U -> the read after the
%   staircase. Raw CSV files are not read, so it is safe while the run is in
%   progress.

txt = fileread(logFile);
L = regexp(txt, '\r?\n', 'split');
iS = find(startsWith(L, ['STAGE10 run ' tag ' ']), 1, 'last');
if isempty(iS)
    fprintf('LIVE %s: run not started yet\n', tag);
    return;
end
tok = regexp(L{iS}, 'sequence ([PDU]+)', 'tokens', 'once');
if isempty(tok)
    fprintf('LIVE %s: no sequence in the run line\n', tag);
    return;
end
seq = tok{1};
iE = numel(L);
for k = iS + 1:numel(L)
    if startsWith(L{k}, 'STAGE10 run ') || startsWith(L{k}, ['RESULT ' tag ' status'])
        iE = k;
        break;
    end
end
pat = 'pbit phase (\d+) check: (\w+) \(contact R = ([\d.eE+-]+|NaN) Ohm, read R = ([\d.eE+-]+|NaN) Ohm\)';
ph = zeros(0, 1);
rd = zeros(0, 1);
for k = iS:iE
    t = regexp(L{k}, pat, 'tokens', 'once');
    if ~isempty(t)
        ph(end + 1, 1) = str2double(t{1}); %#ok<AGROW>
        rd(end + 1, 1) = str2double(t{4}); %#ok<AGROW>
    end
end
read = NaN(1, 5000);
read(ph) = rd;

% plan layout (pbit_r4c5_stage10.m, default settings); phase 1 = the first check
rampV = [0.80 + 0.02 * (0:20), 1.25, 1.30];
nRamp = numel(rampV);
nD = 10;
nUw = 44;
fprintf('LIVE %s: sequence %s, last check phase %d, %d checks logged\n', tag, seq, max([ph; 0]), numel(ph));
p = 1;
pos = 0;
last = '-';
for u = 1:numel(seq)
    pb = p;
    switch seq(u)
        case 'P'
            pos = pos + 1;
            p0 = p + 5;                         % 3 RESET holds, read hold, check (R0)
            pr = p0 + 2 * (1:nRamp);            % ramp hold, check
            p1 = pr(end) + 2;                   % read hold, check (final)
            p = p1;
            if isnan(read(p0))
                fprintf('LIVE %s U%d P: not reached yet\n', tag, u);
                break;
            end
            r0 = read(p0);
            rr = read(pr);
            q = rr / r0;
            jo = find(q <= 0.85, 1);
            jr = find(q <= 0.65, 1);
            kL = find(~isnan(rr), 1, 'last');
            sOn = 'none';
            if ~isempty(jo); sOn = sprintf('%+.2f V', rampV(jo)); end
            sRd = 'none';
            if ~isempty(jr); sRd = sprintf('%+.2f V', rampV(jr)); end
            if isempty(kL)
                sL = 'none';
            else
                sL = sprintf('%.1f (%d of %d)', rr(kL), kL, nRamp);
            end
            fprintf('LIVE %s U%d P (pos %d, after %s): R0 %.1f, V_on %s, V_rd %s, last ramp read %s, final %.1f\n', ...
                    tag, u, pos, last, r0, sOn, sRd, sL, read(p1));
        case 'D'
            pos = 0;
            last = 'D';
            pc = p + 5 * (1:nD);                % 3 RESET holds, SET hold, check
            p = pc(end);
            r = read(pc);
            if isnan(r(1))
                fprintf('LIVE %s U%d D: not reached yet\n', tag, u);
                break;
            end
            k = find(~isnan(r), 1, 'last');
            fprintf('LIVE %s U%d D: read before %.1f, SET reads %s (%d of %d)\n', tag, u, read(pb), ...
                    mat2str(round(r(1:k), 1)), k, nD);
        case 'U'
            pos = 0;
            last = 'U';
            pc = p + nUw + 1;                   % 44 staircase holds, check
            p = pc;
            if isnan(read(pc))
                fprintf('LIVE %s U%d U: not finished yet\n', tag, u);
                break;
            end
            fprintf('LIVE %s U%d U: read before %.1f, after the staircase %.1f\n', tag, u, read(pb), read(pc));
    end
end
end
