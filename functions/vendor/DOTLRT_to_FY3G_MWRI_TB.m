function  TB_MWRI = DOTLRT_to_FY3G_MWRI_TB(TB_DOTLRT,frequency_channel)
%   函数功能: 根据极轨卫星载荷的频率换算成DOTLRT计算的频率编号，因为DOTLRT计算的时候有些是多边带            
%            
%   输入参数:
%   TB_DOTLRT                      :所有边带频点的DOTLRT计算亮温，包括两个极化
%   frequency_channel              ：要计算的ATMS频率通道编号

%   输出参数：
%   TB_ATMS                        : 转换后的ATMS模拟观测亮温
%   by 陈柯 2019.10.15  ******************************************************
[Dim_row,Dim_col,~]= size(TB_DOTLRT); 
num_freqence_channel = length(frequency_channel);
TB_MWRI = zeros(Dim_row,Dim_col,num_freqence_channel); 
index = 0;
for k = 1:num_freqence_channel
    switch frequency_channel(k)
        case 1
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);
        case 2
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);
        case 3
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);
        case 4
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);        
        case 5
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);
        case 6
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);
        case 7
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);
        case 8
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);      
        case 9
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);
        case 10
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);
        case 11
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);           
        case 12
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);           
        case 13
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);            
        case 14
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);             
        case 15
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);      
        case 16
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);
        case 17
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);
        case 18
           index = index+1; 
           TB_MWRI(:,:,k) = TB_DOTLRT(:,:,index);            
        case 19
           index = index+2; 
           TB_MWRI(:,:,k) = mean(TB_DOTLRT(:,:,index-1:index),3);  
        case 20
           index = index+2; 
           TB_MWRI(:,:,k) = mean(TB_DOTLRT(:,:,index-1:index),3);  
        case 21
           index = index+2; 
           TB_MWRI(:,:,k) = mean(TB_DOTLRT(:,:,index-1:index),3);  
        case 22
           index = index+2; 
           TB_MWRI(:,:,k) = mean(TB_DOTLRT(:,:,index-1:index),3);   
        case 23
           index = index+2; 
           TB_MWRI(:,:,k) = mean(TB_DOTLRT(:,:,index-1:index),3);  
        case 24
           index = index+2; 
           TB_MWRI(:,:,k) = mean(TB_DOTLRT(:,:,index-1:index),3);  
        case 25
           index = index+2; 
           TB_MWRI(:,:,k) = mean(TB_DOTLRT(:,:,index-1:index),3);  
        case 26
           index = index+2; 
           TB_MWRI(:,:,k) = mean(TB_DOTLRT(:,:,index-1:index),3);  
    end
%     disp(index)
end