function  [DOTLRT_freq_index,flag_V_polarization] = FY3G_MWRI_to_DOTLRT_channel_index(POES_channel)
%   函数功能: 根据极轨卫星载荷的频率换算成DOTLRT计算的频率编号，因为DOTLRT计算的时候有些是多边带            
%            
%   输入参数:
%   frequency_channel              ：要计算的FY3G_MWRI频率通道编号

%   输出参数：
%     DOTLRT_freq_index            : 要计算的DOTLRT的频点编号
%    flag_V_polarization           :垂直极化标志位
%   by 陈柯 2019.10.15  ******************************************************
num_channel = length(POES_channel);
DOTLRT_freq_index = [];
flag_V_polarization = [];
for k = 1:num_channel
    switch POES_channel(k)
        case 1
           DOTLRT_freq_index = [DOTLRT_freq_index,1];
           flag_V_polarization = [flag_V_polarization,1];
        case 2
           DOTLRT_freq_index = [DOTLRT_freq_index,2];
           flag_V_polarization = [flag_V_polarization,0];
        case 3
           DOTLRT_freq_index = [DOTLRT_freq_index,3];
           flag_V_polarization = [flag_V_polarization,1];
        case 4
           DOTLRT_freq_index = [DOTLRT_freq_index,4];
           flag_V_polarization = [flag_V_polarization,0];
        case 5
           DOTLRT_freq_index = [DOTLRT_freq_index,5];
           flag_V_polarization = [flag_V_polarization,1];
        case 6
           DOTLRT_freq_index = [DOTLRT_freq_index,6];
           flag_V_polarization = [flag_V_polarization,0];
        case 7
           DOTLRT_freq_index = [DOTLRT_freq_index,7];
           flag_V_polarization = [flag_V_polarization,1];
        case 8
           DOTLRT_freq_index = [DOTLRT_freq_index,8];
           flag_V_polarization = [flag_V_polarization,0];
        case 9
           DOTLRT_freq_index = [DOTLRT_freq_index,9];
           flag_V_polarization = [flag_V_polarization,1];
        case 10
           DOTLRT_freq_index = [DOTLRT_freq_index,10];
           flag_V_polarization = [flag_V_polarization,0];
        case 11
           DOTLRT_freq_index = [DOTLRT_freq_index,11];
           flag_V_polarization = [flag_V_polarization,1];
        case 12
           DOTLRT_freq_index = [DOTLRT_freq_index,12];
           flag_V_polarization = [flag_V_polarization,0];
        case 13
           DOTLRT_freq_index = [DOTLRT_freq_index,13];
           flag_V_polarization = [flag_V_polarization,1];
        case 14
           DOTLRT_freq_index = [DOTLRT_freq_index,14]; 
           flag_V_polarization = [flag_V_polarization,0];
        case 15
           DOTLRT_freq_index = [DOTLRT_freq_index,15];
           flag_V_polarization = [flag_V_polarization,1];
        case 16
           DOTLRT_freq_index = [DOTLRT_freq_index,16];
           flag_V_polarization = [flag_V_polarization,0];
        case 17
           DOTLRT_freq_index = [DOTLRT_freq_index,17];
           flag_V_polarization = [flag_V_polarization,1];
        case 18
           DOTLRT_freq_index = [DOTLRT_freq_index,18];  
           flag_V_polarization = [flag_V_polarization,0];
        case 19
           DOTLRT_freq_index = [DOTLRT_freq_index,19,20];
           flag_V_polarization = [flag_V_polarization,0,0];
        case 20
           DOTLRT_freq_index = [DOTLRT_freq_index,21,22];
           flag_V_polarization = [flag_V_polarization,1,1];
        case 21
           DOTLRT_freq_index = [DOTLRT_freq_index,23,24];
           flag_V_polarization = [flag_V_polarization,1,1];
        case 22
           DOTLRT_freq_index = [DOTLRT_freq_index,25,26]; 
           flag_V_polarization = [flag_V_polarization,1,1];
        case 23
           DOTLRT_freq_index = [DOTLRT_freq_index,27,28]; 
           flag_V_polarization = [flag_V_polarization,1,1];
        case 24
           DOTLRT_freq_index = [DOTLRT_freq_index,29,30]; 
           flag_V_polarization = [flag_V_polarization,0,0];
        case 25
           DOTLRT_freq_index = [DOTLRT_freq_index,31,32]; 
           flag_V_polarization = [flag_V_polarization,0,0];
        case 26
           DOTLRT_freq_index = [DOTLRT_freq_index,33,34]; 
           flag_V_polarization = [flag_V_polarization,0,0];
    end
    
end

