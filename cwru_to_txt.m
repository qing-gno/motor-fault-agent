% cwru_to_txt.m
% 把 CWRU 轴承数据集的 .mat 文件转成"每行一个采样值"的 txt，供 C 程序读取。
%
% 用法:
%   1. 把 srcDir 改成你存放 .mat 的目录
%   2. 把 dstDir 改成输出 txt 的目录
%   3. 直接运行本脚本
%
% 说明:
%   CWRU 的 .mat 里通常有 X097_DE_time(驱动端振动) 和 X097RPM(转速) 等变量，
%   本脚本只导出名字以 _DE_time 或 _FE_time 结尾的时域数据。

srcDir = 'D:\CWRU\12k_DE';   % <-- 改成你的 .mat 目录
dstDir = 'D:\CWRU\txt';      % <-- 改成输出目录

if ~exist(dstDir, 'dir')
    mkdir(dstDir);
end

files = dir(fullfile(srcDir, '*.mat'));
fprintf('found %d mat files in %s\n', numel(files), srcDir);

for k = 1:numel(files)
    S = load(fullfile(srcDir, files(k).name));
    fn = fieldnames(S);
    found = false;

    % 优先导出名字以 _DE_time / _FE_time 结尾的时域变量
    for j = 1:numel(fn)
        nm = fn{j};
        if ~isempty(regexp(nm, '_(DE|FE)_time$', 'once'))
            data = S.(nm);
            data = data(:);   % 统一成列向量

            base = files(k).name(1:end-4);
            outName = fullfile(dstDir, sprintf('%s_%s.txt', base, nm));

            fid = fopen(outName, 'w');
            if fid < 0
                fprintf('[ERROR] cannot write %s\n', outName);
                continue;
            end
            fprintf(fid, '%.6f\n', data);
            fclose(fid);

            fprintf('%s -> %s  (%d samples)\n', files(k).name, outName, numel(data));
            found = true;
        end
    end

    % 兜底: 没找到标准命名时，导出文件里最长的数值向量
    if ~found
        bestName = '';
        bestLen = 0;
        for j = 1:numel(fn)
            v = S.(fn{j});
            if isnumeric(v) && numel(v) > bestLen
                bestLen = numel(v);
                bestName = fn{j};
            end
        end
        if bestLen > 1000
            data = S.(bestName);
            data = data(:);
            base = files(k).name(1:end-4);
            outName = fullfile(dstDir, sprintf('%s_%s.txt', base, bestName));

            fid = fopen(outName, 'w');
            if fid < 0
                fprintf('[ERROR] cannot write %s\n', outName);
                continue;
            end
            fprintf(fid, '%.6f\n', data);
            fclose(fid);

            fprintf('[fallback] %s -> %s  (%d samples, var=%s)\n', ...
                    files(k).name, outName, numel(data), bestName);
        else
            fprintf('[WARN] %s: no usable data vector found\n', files(k).name);
        end
    end
end

fprintf('done. txt files are in %s\n', dstDir);
