function  atmosphere_data  = WRFdata_quality_control(WRF_data)
%   函数功能: 对WRF大气参数进行质量控制，去掉大气参数中的负值和NaN值          
%            
%   输入参数:
%   atmosphere                     ：待质量控制的DOTLRT输入大气参数

%   输出参数：
%   atmosphere_data                : 将负值和NaN值置零后的大气参数。 
%   by 陈柯 2019.11.01  **************************************************[****
[~,~,Dim_Z]=size(WRF_data);
atmosphere_data = WRF_data;
for Z_index = 1:Dim_Z
    WRF_single_layer = WRF_data(:,:,Z_index);
    [row,col]=find(WRF_single_layer<0);
    atmosphere_data(row,col,Z_index) = 0;
    [row,col]=find(isnan(WRF_single_layer));
    atmosphere_data(row,col,Z_index) = 0;    
end




