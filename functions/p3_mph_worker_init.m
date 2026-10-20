function p3_mph_worker_init(scratchroot)
% p3_mph_worker_init  parpool worker 初始化: 每 worker 建独立工作目录并 cd
%   隔离 Fortran 固定文件名 cwd 写入 (dotlrt_diag.txt / dotlrt_p3habit_diag.txt,
%   每次 RT status='replace'); 同名覆盖写, 无跨 worker 共享文件。
%   由客户端 parfevalOnAll 调用一次/池; 不在逐像元循环内建目录。
w = getCurrentWorker;
wdir = fullfile(scratchroot, sprintf('worker_%d', w.ProcessId));
if ~exist(wdir, 'dir'), mkdir(wdir); end
cd(wdir);
end
