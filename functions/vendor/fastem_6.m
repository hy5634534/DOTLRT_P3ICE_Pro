function [Emissivity, Reflectivity] = fastem_6( Frequency,Zenith_Angle,...
    Temperature,Salinity,Wind_Speed,Rel_Azimuth)
%FASTEM_6 与 fastem_5.m 同签名的 FASTEM-6 适配器（heym 2026-09-18）
%  底层调用 mex_matlab_fastem6（NWP SAF RTTOV rttov_fastem5.F90 v6 分支，
%  fastem_version 默认初始化为 6）。接口约定与 calcemis.m 一致：
%  Rel_Azimuth = 风向角 - 卫星方位角，calcemis 传入的卫星方位角恒为 0，
%  故此处 azangle=0，风向角=Rel_Azimuth，由 u/v 分量还原风向。
%  输入标量（double），输出与 fastem_5.m 相同的 1x4 Stokes [V H S3 S4]。
if nargin < 6 || isempty(Rel_Azimuth), Rel_Azimuth = 0; end

% 轨道参数：DOTLRT 卫星高度 407 km，地球半径 6371 km
ratio_orbit = (6371 + 407) / 6371;

% 风速/相对方位角 -> u,v 风分量（与 calcemis.m 中风向角定义一致）
u = Wind_Speed * cosd(Rel_Azimuth);
v = Wind_Speed * sind(Rel_Azimuth);

% FASTEM-6 内部由 u/v 和卫星方位角自行确定相对方位角，故 azangle 取 0
azangle = 0;

% mex 要求所有变量为 double
[emissstokes, reflectstokes] = mex_matlab_fastem6( ...
    double(ratio_orbit), double(Frequency), double(Zenith_Angle), ...
    double(azangle), double(u), double(v), ...
    double(Temperature), double(Salinity));

Emissivity   = emissstokes;    % [V H S3 S4]
Reflectivity = reflectstokes;
end
