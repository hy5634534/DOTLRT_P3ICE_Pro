function TbMap = DOTLRT_MWRI_beam_convolve(TbMap, along_km, cross_km)
% DOTLRT_MWRI_beam_convolve  对 FY3G MWRI 模拟亮温做天线足迹(视场)高斯卷积
%
% 目的: DOTLRT 计算的是逐像元的模拟亮温 TbMap，而 MWRI 观测 TA 是天线足迹内的
% 加权平均。把模拟亮温平滑到各通道天线足迹的等效分辨率（即"TB 到 TA"的
% 视场填充矫正），可消除细网格模拟(如 3 km WRF)与观测之间因分辨率不同而
% 造成的虚假差异。高斯卷积保均值，因此对 OMB 偏差(bias)几乎没有影响，
% 主要修正方差、RMSE、功率谱等结构类统计量。
%
% 实现与 Python 版波束卷积脚本一致: 可分离高斯核, 截断半径 truncate=4.0*sigma
% (等价于 scipy.ndimage.gaussian_filter 默认截断), 边界复制填充
% (等价于 scipy 的 mode='nearest')。
%
% 输入:
%   TbMap    - 模拟亮温，尺寸 [沿轨行数, 交轨列数, 通道数]（MWRI CH1-26）
%              第1维=沿轨(行间距 2.20 km)，第2维=交轨(列间距 11.64 km)
%   along_km - 沿轨像元间距 (km)，默认 2.20
%   cross_km - 交轨像元间距 (km)，默认 11.64
% 输出:
%   TbMap    - 足迹卷积后的模拟亮温，尺寸不变
%
% 各通道足迹(FWHM 半功率波束宽度，沿轨 km × 交轨 km)，来源: WMO OSCAR MWRI-RM
% 及 JAXA-IPWG / NSMC 官方指标:
%   CH 1-2   10.65 GHz   21 × 35
%   CH 3-4   18.7 GHz    14 × 23
%   CH 5-6   23.8 GHz    13 × 21
%   CH 7-8   36.5 GHz     9 × 15
%   CH 9-10  89 GHz       5 ×  8
%   CH 11-12 50.3 GHz     7 × 11
%   CH 13-14 52.61 GHz    7 × 11
%   CH 15-16 53.24 GHz    7 × 11
%   CH 17-18 53.75 GHz    7 × 11
%   CH 19-22 118 GHz      4 ×  7
%   CH 23    166 GHz      4 ×  6
%   CH 24-26 183 GHz      4 ×  7
%
% 调用方式(主程序中，配合标志位):
%   flag_beam_convolve = 1;   % 1=做卷积矫正, 0=不矫正
%   if flag_beam_convolve == 1
%       TbMap = DOTLRT_MWRI_beam_convolve(TbMap);
%   end
%
% 注: 由 Python 版波束卷积脚本(beam_convolve.py)改写, 2026.09.15

if nargin < 2, along_km = 2.20; end    % 沿轨像元间距 (km)
if nargin < 3, cross_km = 11.64; end   % 交轨像元间距 (km)

FWHM2SIG = 2.355;   % 半功率宽度 FWHM = 2.355 * sigma

% 每组: [起始通道, 结束通道, 沿轨FWHM(km), 交轨FWHM(km)]
beam_groups = [ 1,  2, 21, 35;   % 10.65 GHz
                3,  4, 14, 23;   % 18.7  GHz
                5,  6, 13, 21;   % 23.8  GHz
                7,  8,  9, 15;   % 36.5  GHz
                9, 10,  5,  8;   % 89    GHz
               11, 12,  7, 11;   % 50.3  GHz
               13, 14,  7, 11;   % 52.61 GHz
               15, 16,  7, 11;   % 53.24 GHz
               17, 18,  7, 11;   % 53.75 GHz
               19, 22,  4,  7;   % 118   GHz
               23, 23,  4,  6;   % 166   GHz
               24, 26,  4,  7];  % 183   GHz

[nrow, ncol, nch] = size(TbMap);
for g = 1:size(beam_groups,1)
    ch0 = beam_groups(g,1);  ch1 = min(beam_groups(g,2), nch);
    if ch0 > nch, continue; end
    % 足迹换算成高斯 sigma(单位: 像元): 第1维=沿轨, 第2维=交轨
    sigma_along = beam_groups(g,3) / (FWHM2SIG * along_km);
    sigma_cross = beam_groups(g,4) / (FWHM2SIG * cross_km);
    % 与 scipy gaussian_filter 一致的核半径(truncate=4.0)
    ra = max(1, floor(sigma_along*4 + 0.5));
    rc = max(1, floor(sigma_cross*4 + 0.5));
    xa = (-ra:ra).';  ka = exp(-xa.^2/(2*sigma_along^2));  ka = ka/sum(ka);
    xc = (-rc:rc);    kc = exp(-xc.^2/(2*sigma_cross^2));  kc = kc/sum(kc);
    kernel = ka * kc;                       % 可分离二维高斯核
    for ch = ch0:ch1
        % 边界复制填充(等价 scipy mode='nearest')后做有效卷积
        pad = TbMap([ones(1,ra), 1:nrow, nrow*ones(1,ra)], ...
                    [ones(1,rc), 1:ncol, ncol*ones(1,rc)], ch);
        TbMap(:,:,ch) = conv2(pad, kernel, 'valid');
    end
end
