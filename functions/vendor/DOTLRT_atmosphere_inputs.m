function  atmosphere_inputs = DOTLRT_atmosphere_inputs(date,slc,Temperature,VaporDensity,QVapor,QCloud,QIce,QNICE, ...
    QIR,QIB,QRain,Height,Pressure,TSK,dataset,saveflag)
% filename = sprintf('../data/%s/%s/WRF_Pressure_Height.mat',dataset,date);
% save (filename,'Pressure','Height'); 
%  pressurename = sprintf('./WRF_pressure.mat');
%        save (pressurename,'Pressure'); 
%   ��������:����DOTLRTģʽ��Ҫ�Ĵ�������������Ѷ���           
%            
%   �������:
%   salinity                       �����Գ�������ĺ����ζ�
%   Temperature_Sea_Surface        �����Գ�������ĺ����¶�
%   Temperature_Land_Surface       �����Գ�������ĵر��¶�
%   u10                            �����Գ��������10��U�����
%   v10                            �����Գ��������10��V�����
%   surface_angles                 ��Ҫ������춥��
%   surface_type,                  �����Գ����������ͣ�ocean��½�� ��land������
%   rowIndex,colIndex,             : �����������ݶ�Ӧ��ԭʼ���ݾ�������б��
%   channel_frequency,             ��Ҫ�����Ƶ��ֵ


%   ���������
%   atmosphere_input            : ��ʼ��DOTLRT���������������4ά���󣬵�����ά�ȣ�Ԫ��1-�߶ȣ�2-��ѹ��3-�¶ȣ�4-ˮ���ܶȣ�5����Һ̬ˮ�ܶȣ�6����Һ̬ˮ�ܶȣ�7-���ܶȣ�8-ѩ�ܶȣ�9- ���ܶ�
%   by �¿� 2019.09.01  **************************************************[****

[Dim_row,Dim_col,Dim_Z] = size(Temperature);    %�����������ʹ�����ֱ�ֲ���
num_DOTLRTlayer = Dim_Z+1;                 % atm + surface level

%��ʼ��DOTLRT���������������4ά���󣬵�����ά�ȣ�Ԫ��1-�߶ȣ�2-��ѹ��3-�¶ȣ�4-ˮ���ܶȣ�5����Һ̬ˮ�ܶȣ�6����Һ̬ˮ�ܶȣ�7-���ܶȣ�8-ѩ�ܶȣ�9- ���ܶ�
atmosphere_inputs = zeros(Dim_row,Dim_col,num_DOTLRTlayer,9);

%���������ѩ�����ܶ�����
CloudDensity   = VaporDensity.* QCloud  ./ QVapor; CloudDensity =  WRFdata_quality_control(CloudDensity);
RainDensity    = VaporDensity.* QRain   ./ QVapor; RainDensity =  WRFdata_quality_control(RainDensity);

% L2path = sprintf('/home/heym/project/FY3G/data/%s/%s/MHP_%s.mat',dataset,date,date);
% RWC_L2 = load(L2path).RWC;
% CWC_L2 = load(L2path).CWC;
% SWC_L2 = load(L2path).SWC;
% RWC_L2 = permute(RWC_L2, [2 3 1]);
% CWC_L2 = permute(CWC_L2, [2 3 1]);
% SWC_L2 = permute(SWC_L2, [2 3 1]);
% RWC_L2 =  WRFdata_quality_control(RWC_L2);
% CWC_L2 =  WRFdata_quality_control(CWC_L2);
% SWC_L2 =  WRFdata_quality_control(SWC_L2);
% height_L2 = [17500, 16500, 15500, 14500, 13500, 12500, 11500, 10500, 9750, 9250, ...
%              8750, 8250, 7750, 7250, 6750, 6250, 5750, 5250, 4750, 4250, ...
%              3750, 3250, 2750, 2250, 1750, 1250, 750, 250];
% % ȷ�����������״ (����RWC��height0��Ԥ�ȶ���)
% [J, K, ~] = size(SWC_L2);          % ��ȡǰ��ά��С
% [H_dim] = size(Height,3);      % ����ά���²�ֵ������
% % ��ʼ��������� (ά��˳�������ӦMATLAB�������ȴ洢)
% Height_reverse = flip(Height, 3);
% RWC_interp = zeros(J, K, H_dim);CWC_interp = zeros(J, K, H_dim);SWC_interp = zeros(J, K, H_dim);
% for j = 1:J
%     for k = 1:K
%         original_data = squeeze(RWC_L2(j,k,:));    
%         target_heights = squeeze(Height_reverse(j,k,:));
%         interp_data = interp1(height_L2, original_data, target_heights,'linear', 'extrap');
%         RWC_interp(j,k,:) = interp_data; 
%     end
% end
% for j = 1:J
%     for k = 1:K
%         original_data = squeeze(CWC_L2(j,k,:));    
%         target_heights = squeeze(Height_reverse(j,k,:));
%         interp_data = interp1(height_L2, original_data, target_heights,'linear', 'extrap');
%         CWC_interp(j,k,:) = interp_data; 
%     end
% end
% for j = 1:J
%     for k = 1:K
%         original_data = squeeze(SWC_L2(j,k,:));    
%         target_heights = squeeze(Height_reverse(j,k,:));
%         interp_data = interp1(height_L2, original_data, target_heights,'linear', 'extrap');
%         SWC_interp(j,k,:) = interp_data; 
%     end
% end
% RainDensity = flip(RWC_interp, 3);
% RainDensity =  WRFdata_quality_control(RainDensity);
% CloudDensity = flip(CWC_interp, 3);
% CloudDensity =  WRFdata_quality_control(CloudDensity);
% SnowDensity = flip(SWC_interp, 3);
% SnowDensity =  WRFdata_quality_control(SnowDensity);
% % 
IceDensity     = VaporDensity.* QIce    ./ QVapor; IceDensity =  WRFdata_quality_control(IceDensity);
SnowDensity    = zeros(size(QIce));       % P3: no snow category
GraupelDensity = zeros(size(QIce));       % P3: no graupel category
Frime          = QIR ./ max(QIce, eps);   % rime mass fraction
rho_rime       = QIR ./ max(QIB, eps);    % rime density (kg/m3)

if saveflag == 1
    filename = sprintf('../data/%s/%s/GDRDCDSDID_Height_T_3km_P3_%s.mat',dataset,date,date);
    save (filename,'GraupelDensity','RainDensity','CloudDensity','SnowDensity','IceDensity','Height','Temperature','Frime','rho_rime'); 
end
% if saveflag == 1
%     filename = sprintf('../data/sea1/%s/WRF_Height_%s.mat',date,date);
%     save (filename,'RainDensity','CloudDensity','SnowDensity','Height'); 
% end
% CloudDensity = zeros(size(VaporDensity));
% RainDensity = zeros(size(VaporDensity));
% SnowDensity = zeros(size(VaporDensity));
% IceDensity = zeros(size(VaporDensity));
% GraupelDensity = zeros(size(VaporDensity));
%����ÿ�������㣬ÿһ��ģ�9��DOTLRT�����������
for rowIndex = 1:Dim_row
    for colIndex = 1:Dim_col
        for layerIndex = 3: num_DOTLRTlayer                   
               atmosphere_inputs(rowIndex,colIndex,layerIndex, 1) = Height(rowIndex,colIndex,layerIndex-1) / 1000;                                              % level altitude (km AGL)
               atmosphere_inputs(rowIndex,colIndex,layerIndex, 2) = (Pressure(rowIndex,colIndex,layerIndex-2)+Pressure(rowIndex,colIndex,layerIndex-1))/2;            % layer pressure (mb)
               atmosphere_inputs(rowIndex,colIndex,layerIndex, 3) = (Temperature(rowIndex,colIndex,layerIndex-2)+Temperature(rowIndex,colIndex,layerIndex-1))/2;      % layer temperature (K)
               atmosphere_inputs(rowIndex,colIndex,layerIndex, 4) = (VaporDensity(rowIndex,colIndex,layerIndex-2)+VaporDensity(rowIndex,colIndex,layerIndex-1))/2;    % layer water vapor density (g/m^3)
               atmosphere_inputs(rowIndex,colIndex,layerIndex, 5) = (CloudDensity(rowIndex,colIndex,layerIndex-2)+CloudDensity(rowIndex,colIndex,layerIndex-1))/2;    % layer cloud liquid density (g/m^3)
               atmosphere_inputs(rowIndex,colIndex,layerIndex, 6) = (RainDensity(rowIndex,colIndex,layerIndex-2)+RainDensity(rowIndex,colIndex,layerIndex-1))/2;      % layer rain density (g/m^3)
               atmosphere_inputs(rowIndex,colIndex,layerIndex, 7) = (IceDensity(rowIndex,colIndex,layerIndex-2)+IceDensity(rowIndex,colIndex,layerIndex-1))/2;        % layer ice density (g/m^3)
               atmosphere_inputs(rowIndex,colIndex,layerIndex, 8) = (SnowDensity(rowIndex,colIndex,layerIndex-2)+SnowDensity(rowIndex,colIndex,layerIndex-1))/2;      % layer snow density (g/m^3)
               atmosphere_inputs(rowIndex,colIndex,layerIndex, 9) = (GraupelDensity(rowIndex,colIndex,layerIndex-2)+GraupelDensity(rowIndex,colIndex,layerIndex-1))/2;% layer graupel density (g/m^3)              
        end
               atmosphere_inputs(rowIndex,colIndex,2, 1) = Height(rowIndex,colIndex,1) / 1000;      % level altitude (km AGL)
               atmosphere_inputs(rowIndex,colIndex,2, 2) = Pressure(rowIndex,colIndex,1);           % layer pressure (mb)
               atmosphere_inputs(rowIndex,colIndex,2, 3) = Temperature(rowIndex,colIndex,1);        % layer temperature (K)
               atmosphere_inputs(rowIndex,colIndex,2, 4) = VaporDensity(rowIndex,colIndex,1);       % layer water vapor density (g/m^3)
               atmosphere_inputs(rowIndex,colIndex,2, 5) = CloudDensity(rowIndex,colIndex,1);       % layer cloud liquid density (g/m^3)
               atmosphere_inputs(rowIndex,colIndex,2, 6) = RainDensity(rowIndex,colIndex,1);        % layer rain density (g/m^3)
               atmosphere_inputs(rowIndex,colIndex,2, 7) = IceDensity(rowIndex,colIndex,1);         % layer ice density (g/m^3)
               atmosphere_inputs(rowIndex,colIndex,2, 8) = SnowDensity(rowIndex,colIndex,1);        % layer snow density (g/m^3)
               atmosphere_inputs(rowIndex,colIndex,2, 9) = GraupelDensity(rowIndex,colIndex,1);     % layer graupel density (g/m^3)    
             % level 1: at surface, set surface temperature; set other parameters to be the same as level 2 at ~30 meters altitude
               atmosphere_inputs(rowIndex,colIndex,1, 1) = 0;
               atmosphere_inputs(rowIndex,colIndex,1, 2) = atmosphere_inputs(rowIndex,colIndex, 2, 2);  % surface pressure, not used
               atmosphere_inputs(rowIndex,colIndex,1, 3) = TSK(rowIndex,colIndex);
               atmosphere_inputs(rowIndex,colIndex,1, 4) = atmosphere_inputs(rowIndex,colIndex, 2, 4);  % surface vapor density, not used     
    end 
end