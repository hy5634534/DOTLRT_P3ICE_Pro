%**************************************************************************
%
%  DOTLRT_FY3G_MWRI_Main_Ver8_batch_all_channels
%    原球形主场景程序 DOTLRT_FY3G_MWRI_Main_Ver8_batch.m 的 MPH 对应版本。
%    模板 (只读, 未修改):
%      /home/heym/project/FY3G/DOTLRT_forward_model/DOTLRT_FY3G_MWRI_Main_Ver8_batch.m
%    保留: 场景配置方式、HDF 切片读取、raw 定标、通道循环、结果数组维度/通道顺序/
%      主要变量名 (TbMap/TbMap_raw/TA_MWRI_*/Long|Lat_MWRI_*/Bias_OMB/RMSE_OMB)、
%      三面板 pcolor(lon,lat) 绘图风格。
%    替换: 冰相计算路径 = P3 一致 PSD 重建 (P3_PSD_reconstruct) + v2 微物理匹配
%      逐层 seg4 habit 选择 (p3_seg4_select_col, 冻结阈值/并列/回退 + dd/4 加密检查) +
%      MPH mex (mex_matlab_mrt_P3ICE_MPH_LUT, ARTS34 LUT（保留原九槽编号） + 软球 Mie 预计算表, l3f=[1 0 0 1]);
%      seg2 沿用 L3 已验证规则; ensemble 关闭、g 修正关闭; 不做 WSM6 冰/雪/霰拆分。
%    修正 (仅本副本, 原程序保持原样): S1/S2 各自定位与角度、全幅/切片索引一致、
%      raw 定标与 QC、域内有效性判定 (域外不 nearest 填充为有效结果)、
%      频率到地表反射率的显式映射。
%    [MPH新增·性能] 进程并行 (parfor): 预处理与 RT 均按像元分块并行; 每 worker
%      独立 cwd 隔离 Fortran 固定文件名 diag 写入 (dotlrt_diag.txt /
%      dotlrt_p3habit_diag.txt, 每次 RT status='replace' 写 cwd, 同名覆盖);
%      客户端按批保存块式断点 (不写几万小文件, 不用共享 Map); 同一像元两边带
%      同任务内顺序计算, 复用该柱 PSD 与 habit 选择; 物理/数值路径与串行逐位一致。
%    全部新增产物仅写本项目 (results/, data/ 断点, scratch/ 临时); 原两个项目/
%      WRF/共享 SSD 只读; 旧 mex/LUT/映射/结果/断点不覆盖。
%
%**************************************************************************
% Independent SeaLand v1: inherited ocean/RT/PSD logic; new surface adapters only.
clc; clearvars -except p3_run_override; close all; tic;
startdir=pwd; cwdguard=onCleanup(@()cd(startdir));
% ---- 路径 (整合版: 全部依赖在本项目内; 原项目/共享 SSD 只读) ----
pdir=fileparts(mfilename('fullpath'));
addpath(pdir, fullfile(pdir,'mex'), fullfile(pdir,'functions'), fullfile(pdir,'functions','vendor'), '-begin');
addpath(fullfile(pdir,'functions','sealand'),'-begin');
%% 用户配置：修改本节后直接点击“运行”，无需 cfg 或其他启动入口。
% 默认：全26通道、ARTS34、fast8、8流＋16 µm，直接运行。
% 低于89 GHz使用原球型HG，89 GHz及以上使用MPH；默认光学积分16 µm。
dataset = 'snow_sea';
run_mode = 'batch';                        % 'single'=单场景; 'batch'=批量(场景目录扫描)
single_scene = '20240104_2046_10to160';
% 场景目录：scene_root/dataset/single_scene；扫描线沿用(first,last]约定。
scene_root = fullfile(fileparts(pdir),'data');
scene_input_mode = 'generic';                  % auto=旧场景冻结兼容，其余通用；generic=强制通用输入
wrf_filename = '';                         % 留空自动选场景内 wrfout_d01_3km_P3_*（含 QNICE/QIR/QIB 的 P3 文件）；多文件时显式指定
wrf_root = '/home/heym/ERA5_snow_sea';      % WRF P3 文件根目录（各场景 wrfout_d01_3km_P3_* 所在，读取自 wrf_root/<scene>/）
mwri_filename = '';                        % 留空自动选场景内 FY3G_MWRI-*.HDF；多文件时显式指定
flag_save = 1;                              % 1=保存 .mat 结果 (results/, 文件名标注 MPH)
flag_imaging = 0;                           % 1=每通道三面板(观测/模拟/O-B)出图
flag_beam_convolve = 1;                     % 1=波束卷积
MWRI_frequency_channel = 1:26;              % Default: all 26 channels, spherical HG below 89 GHz and P3 above.
mode = 'continue';                          % 'continue'=已有完整结果时校验复用; 'overwrite'=重算（无断点续传）
num_workers = 32;                           % 32-worker 正式并行（启动环境约束见 ../AGENTS.md §7）
% 其他运行选项（一般保持默认）
wrf_txt_dir = '';                          % 可选配对NCL温湿度TXT；缺省从WRF计算
salinity_file = '';                        % 默认使用同原球形方案的SSS_global_0.5.mat；可显式覆盖
sea_salinity = [];                         % 留空使用全球盐度场；显式数值可覆盖为常数PSU
flag_save_diag = 0;                         % 0=仅保留 worker 临时诊断；逐像元归档尚未实现
flag_parallel = 1;                          % [MPH新增·性能] 1=进程池并行 (parfor 分块); 0=串行 (数值路径一致)
CHUNK = 0;                                  % 0=自动整通道一批 (批大小=本场景全部像元 nfov*nline); 测试/续算可覆盖为具体值
native_diag_memory=false; % SeaLand native diagnostics remain inside this Pro workspace.
keep_worker_pool=false; % Full validation may retain our workers and exact Mie tables across modes.
physics_mode='MPH';
habit_family='G16'; % 候选集合模式：G9 / G16 / G27 / G34；默认G16。
habit_count=34; % 底层LUT/MEX容量保持34；日常只改habit_family。9仅供旧内核回归。
selection_profile='fast8'; % 'fast8'=8/2 µm初选/复查；'validated'=2/0.5 µm。
mex_function='mex_matlab_mrt_P3ICE_TBONLY_DD16_H34_LIQPSD_T1'; % 当前已接受16 µm内核；不传液态PSD扩展，保留SeaLand原指数谱
high_reference_online=false; % Validation/reference option: exact bhmie at approved 4 um.
use_tb_cache=true;
rt_profile='tb_only_dd16';           % 已接受16 µm光学积分；保留原SeaLand PSD与海陆地表规则。
rt_num_streams=8;                     % 8=现有角度精度；6/4=近似试算，先查看亮温差。
run_label='sealand_v1';
telsem_root=fullfile(pdir,'data','telsem2_v1');
allow_telsem_angle_extrapolation=true; % User confirmed official 70/80-degree extension, 2026-11-03.
fov_subset=[];                        % 整场留空；测试可指定视场编号
line_subset=[];                       % 整场留空；测试可指定场景内扫描线编号
% 场景数据只在内存复用，结束只保存一个自包含亮温MAT；共享粒子查找表保留。
reuse_complete_result=true;           % continue时校验并直接复用已完成结果
retain_run_diagnostics=false;          % 默认只保存紧凑习性记录；true保留逐层诊断表
pin_result=false;                     % true=保护本次产物，测试/需要长期保留的预览可设置
capture_rt_fixture=false;             % 仅自动测试使用，限制为不超过3像元。
experiment_output_dir='';             % 实验覆盖项；默认沿用正式场景目录。
%% 运行初始化：以下无需日常修改；兼容覆盖参数仅供自动化测试使用。
allowed={'scene_root','scene_input_mode','wrf_filename','wrf_root','mwri_filename','wrf_txt_dir','salinity_file','sea_salinity', ...
    'dataset','run_mode','single_scene','flag_save','flag_imaging','flag_beam_convolve', ...
    'MWRI_frequency_channel','mode','flag_save_diag', ...
    'use_tb_cache','high_reference_online','flag_parallel','num_workers','CHUNK','keep_worker_pool','native_diag_memory','physics_mode','mex_function','run_label', ...
    'fov_subset','line_subset','selection_profile', ...
    'reuse_complete_result','retain_run_diagnostics','pin_result', ...
    'rt_profile','rt_num_streams','capture_rt_fixture','habit_count','habit_family','experiment_output_dir', ...
    'telsem_root','allow_telsem_angle_extrapolation'};
if exist('p3_run_override','var')
    names=fieldnames(p3_run_override);
    for oi=1:numel(names)
        assert(ismember(names{oi},allowed),'P3:UnknownOverride','Unknown option %s',names{oi});
        eval([names{oi} '=p3_run_override.(names{oi});']);
    end
end
assert(strcmp(scene_input_mode,'generic'),'SeaLand:InputMode','SeaLand requires generic scene inputs');
assert(num_workers<=32,'SeaLand:WorkerLimit','This release supports at most 32 workers');
% G34沿用原all身份与输出名；旧内核及S1/S3控制测试保留原默认路径。
if ~exist('p3_run_override','var') || ~isfield(p3_run_override,'habit_family')
    if habit_count==9 || ~strcmp(physics_mode,'MPH'),habit_family='all';end
end
assert(ismember(habit_family,{'G9','G16','G27','G34','all'}), ...
    'P3:HabitFamily','habit_family must be G9, G16, G27 or G34');
if strcmp(habit_family,'G34'),habit_family='all';end
% Direct execution applies normal priority, idle physical cores and single threads.
rt_resource_defaults(pdir,1+logical(flag_parallel)*(num_workers-1));
resource_config=p3_resource_policy(struct('num_workers',num_workers));
num_workers=resource_config.num_workers;
clear resource_config;
selection_policy=p3_selection_policy(selection_profile);
selection_dd=selection_policy.selection_dd_um*1e-6;
refinement_dd=selection_policy.refinement_dd_um*1e-6;
fprintf('[selection] %s: initial %.3g um, refine %.3g um; trial=%d\n', ...
    selection_profile,selection_policy.selection_dd_um,selection_policy.refinement_dd_um,selection_policy.trial);
assert(strcmp(rt_profile,'tb_only_dd16')&&habit_count==34&&strcmp(physics_mode,'MPH')&&~high_reference_online, ...
    'SeaLand:AcceptedDefault','SeaLand production requires the accepted16 H34 MPH path');
rt_policy=p3_default16_policy(pdir);mex_function=rt_policy.kernel;
if habit_count==9,rt_policy.reference_kernel=mex_function;end
optical_dd_um=rt_policy.optical_dd_um;
assert(ismember(rt_num_streams,[4 6 8]),'P3:RTStreams','Supported RT streams are 4,6,8');
if capture_rt_fixture
    assert(~isempty(fov_subset)&&~isempty(line_subset) ...
        &&numel(fov_subset)*numel(line_subset)<=3,'P3:RTCaptureBound','Capture is limited to three pixels');
end
assert(~rt_policy.trial||~high_reference_online,'P3:RTOnlineProfile','Use reference profile for online reference optics');
assert(flag_save_diag==0,'P3:UnsupportedDiagArchive','Per-pixel diagnostic archiving is not implemented');
assert(ismember(physics_mode,{'MPH','S1','S3'}),'P3:InvalidPhysics','Unknown physics mode');
assert(isempty(regexp(run_label,'[^a-zA-Z0-9_-]','once')),'P3:RunLabel','Use letters/digits/_/- in run_label');
validateattributes(CHUNK,{'numeric'},{'scalar','integer','nonnegative'});
assert(ismember(mode,{'continue','overwrite'}),'SeaLand:Mode','mode must be continue or overwrite');
validateattributes(high_reference_online,{'numeric','logical'},{'scalar','finite'});
assert(ismember(high_reference_online,[0 1]));
validateattributes(use_tb_cache,{'numeric','logical'},{'scalar','finite'});
assert(ismember(use_tb_cache,[0 1]));
speed_policy=p3_speed123_policy();
low_mex=rt_policy.kernel;
low_hash=p3_file_md5(fullfile(pdir,'mex',[low_mex '.mexa64']));
online_mex=rt_policy.online_kernel;
CH=p3_all_channel_routes(MWRI_frequency_channel); % 在读取大文件/启动进程池前拒绝未支持通道
% ---- 场景列表 (同原程序) ----
assert(ismember(run_mode,{'single','batch'}),'P3:RunMode','Use single or batch');
folderPath = fullfile(scene_root,dataset);
if strcmpi(run_mode, 'single')
    scene_list = {single_scene};
else
    files = dir(fullfile(folderPath, '*'));
    scene_list = {};
    for i = 1:length(files)
        if files(i).isdir && ~isempty(regexp(files(i).name,'^\d{8}_\d{4}_\d+to\d+$','once'))
            scene_list{end+1} = files(i).name; %#ok<AGROW>
        end
    end
end

for idx = 1:length(scene_list)
    tic;
    date = scene_list{idx};
    if flag_save==1&&isempty(fov_subset)&&isempty(line_subset)&&isempty(experiment_output_dir)&&~capture_rt_fixture&&isequal(MWRI_frequency_channel,1:26)
        if strcmp(habit_family,'all'),saved_family='G34';else,saved_family=habit_family;end
        saved_file=fullfile(folderPath,date,sprintf('DOTLRT_TB_%s_%s_%s.mat',date,physics_mode,saved_family));
        if isfile(saved_file)
            saved=load(saved_file,'meta_out');
            assert(p3_tb_product('reuse',saved_file,saved.meta_out.run_identity),'SeaLand:SavedProduct','Invalid completed scene');
            fprintf('EXISTING_RESULT_PRESERVED scene=%s optical_dd_um=%g new_RT=0 file=%s\n', ...
                date,saved.meta_out.run_config.optical_dd_um,saved_file);
            clear saved;continue;
        end
    end
    scene_options=struct('scene_root',scene_root,'scene_input_mode',scene_input_mode, ...
        'wrf_filename',wrf_filename,'wrf_root',wrf_root,'mwri_filename',mwri_filename,'wrf_txt_dir',wrf_txt_dir, ...
        'salinity_file',salinity_file,'sea_salinity',sea_salinity);
    D=p3_scene_descriptor(pdir,dataset,date,scene_options);
    W=p3_sealand_wrf(D.wrf);surface_fields=cell(1,2);
    surface_identity=p3_sealand_telsem('identity',telsem_root);
    legacy_scene=D.legacy;WRFfile=D.wrf;MWRI_filename=D.hdf;
    source_meta=struct('legacy_frozen',legacy_scene,'descriptor',D,'vertical_levels',60,'surface','sea_land');
    [~,nonce]=fileparts(tempname); run_id=[datestr(now,'yyyymmddTHHMMSSFFF') '_' nonce];
    disp(date);
    UnderscoreIndex = strfind(date, '_');
    lastUnderscoreIndex = UnderscoreIndex(end);
    slc = date(lastUnderscoreIndex + 1:end);
    disp(slc)
    Inputfile_path = D.folder;
    % ---- 场景几何 (同原程序) ----
    toIndex = strfind(slc, 'to');
    part1 = slc(1:toIndex(1)-1);
    part2 = slc(toIndex(1)+2:end);
    start_line = str2num(part1)+1; %#ok<ST2NM>
    num_scanline = str2num(part2)+1 - start_line; %#ok<ST2NM>
    orbit_height = 407;
    frequency_channel = {'CH1-10.65V GHz','CH2-10.65H GHz','CH3-18.7V GHz','CH4-18.7H GHz','CH5-23.8V GHz','CH6-23.8H GHz','CH7-36.5V GHz','CH8-36.5H GHz','CH9-89V GHz','CH10-89H GHz',...
        'CH11-50.3V GHz','CH12-50.3H GHz','CH13-52.61V GH', 'CH14-52.61H GHz','CH15-53.24V GHz','CH16-53.24H GHz','CH17-53.75V GHz','CH18-53.75H GHz','CH19-118.7503+3.2V GHz',...
        'CH20-118.7503+2.1V GHz','CH21-118.7503+1.4V GHz','CH22-118.7503+1.2V GHz','CH23-165.5+0.75V GHz', 'CH24-183.31+2.0V GHz','CH25-183.31+3.4V GHz', 'CH26-183.31+7.0V GHz'};
    num_streams = 8; surface_angles = 0:10:80; num_surface_angles = length(surface_angles);
    f0 = 118.7503; f1 = 183.31;
    DOTLRT_freq_spec=[10.65,0,0,200,0.05,1;  10.65,0,0,200,0.05,2;  18.7,0,0,200,0.05,3;  18.7,0,0,200,0.05,4;
                      23.8,0,0,200,0.05,5; 23.8,0,0,200,0.05,6; 36.5,0,0,200,0.05,7;  36.5,0,0,200,0.05,8;
                      89,0,0,200,0.05,9;   89,0,0,200,0.05,10;  50.3,0,0,200,0.05,11; 50.3,0,0,200,0.05,12;
                      52.61,0,0,200,0.05,13; 52.61,0,0,200,0.05,14; 53.24,0,0,200,0.05,15; 53.24,0,0,200,0.05,16;
                      53.75,0,0,200,0.05,17; 53.75,0,0,200,0.05,18; f0+3.2,0,0,200,0.05,19; f0-3.2,0,0,200,0.05,19;
                      f0+2.1,0,0,200,0.05,20; f0-2.1,0,0,200,0.05,20; f0+1.4,0,0,200,0.05,21; f0-1.4,0,0,200,0.05,21;
                      f0+1.2,0,0,200,0.05,22; f0-1.2,0,0,200,0.05,22; 165.5+0.75,0,0,200,0.05,23; 165.5-0.75,0,0,200,0.05,23;
                      f1+2.0,0,0,200,0.05,24; f1-2.0,0,0,200,0.05,24; f1+3.4,0,0,200,0.05,25; f1-3.4,0,0,200,0.05,25;
                      f1+7.0,0,0,200,0.05,26; f1-7.0,0,0,200,0.05,26;];
    rng = [start_line, start_line+num_scanline-1];
    fprintf('场景 %s | 线 %d:%d (n=%d) | 通道 %s | 并行=%d (workers=%d)\n', ...
        date, rng(1), rng(2), num_scanline, mat2str(MWRI_frequency_channel), flag_parallel, num_workers);

    %% PartI. 读 MWRI L1 (S1/S2 各自切片 + raw 定标 + QC) *******************************
    scene_obs=p3_sealand_observation(MWRI_filename,rng);
    scene_times=scene_obs.times;scene_satflags=scene_obs.satflags;
    twrf=D.wrf_time;
    data_BT_imag  = h5read(MWRI_filename,'/S1/Data/EARTH_OBSERVE_BT_10_to_89GHz');   % 全幅 [10 492 1649]
    data_BT_sound = h5read(MWRI_filename,'/S2/Data/EARTH_OBSERVE_BT_50_to_183GHz');  % 全幅 [16 492 1649]
    Lat_MWRI_imag   = double(h5read(MWRI_filename,'/S1/Geolocation/Latitude'));
    Long_MWRI_imag  = double(h5read(MWRI_filename,'/S1/Geolocation/Longitude'));
    Zenith_angle_MWRI_imag = double(h5read(MWRI_filename,'/S1/Geolocation/Sensor_Zenith'))*0.01;
    Lat_MWRI_sound   = double(h5read(MWRI_filename,'/S2/Geolocation/Latitude'));
    Long_MWRI_sound  = double(h5read(MWRI_filename,'/S2/Geolocation/Longitude'));
    Zenith_angle_MWRI_sound = double(h5read(MWRI_filename,'/S2/Geolocation/Sensor_Zenith'))*0.01;
    QAs1 = double(h5read(MWRI_filename,'/S1/QA/QA_Scan_Flag')); QAs1 = QAs1(rng(1):rng(2));
    QAs2 = double(h5read(MWRI_filename,'/S2/QA/QA_Scan_Flag')); QAs2 = QAs2(rng(1):rng(2));
    S1raw = double(data_BT_imag(:,:,rng(1):rng(2)));   % 切片 [10 492 100]
    S2raw = double(data_BT_sound(:,:,rng(1):rng(2)));  % 切片 [16 492 100]
    TA_MWRI_imag  = permute(S1raw*0.01+327.68,[2,3,1]);
    TA_MWRI_sound = permute(S2raw*0.01+327.68,[2,3,1]);
    Lat_MWRI_imag   = Lat_MWRI_imag(:,rng(1):rng(2));   Long_MWRI_imag  = Long_MWRI_imag(:,rng(1):rng(2));
    Lat_MWRI_sound  = Lat_MWRI_sound(:,rng(1):rng(2));  Long_MWRI_sound = Long_MWRI_sound(:,rng(1):rng(2));
    Zenith_angle_MWRI_imag  = Zenith_angle_MWRI_imag(:,rng(1):rng(2));
    Zenith_angle_MWRI_sound = Zenith_angle_MWRI_sound(:,rng(1):rng(2));
    [Dim_row, Dim_col] = size(Zenith_angle_MWRI_sound);
    nfov = Dim_row; nline = Dim_col;   % 492 x 100
    if CHUNK<=0, CHUNK=nfov*nline; end   % 整通道一批: 批大小=本场景全部像元
    assert(isequal(size(Lat_MWRI_imag),size(Lat_MWRI_sound),size(Zenith_angle_MWRI_imag), ...
        size(Zenith_angle_MWRI_sound)),'P3:ObservationShape','S1/S2 grids must have the same scan/FOV dimensions');
    fprintf('网格: S1/S2 均为 %d fov x %d 线\n', nfov, nline);
    % 哨兵A/C (只读断言: 全幅/切片索引一致 + raw 定标 + 中心观测/角度)
    if legacy_scene
    sc1=[265 38; 255 36; 275 36; 255 40; 275 40]; sc2=[268 34; 258 32; 278 32; 258 36; 278 36];
    for k=1:5
        fv=sc1(k,1); li=sc1(k,2); lf=1150+li;
        assert(abs(TA_MWRI_imag(fv,li,9)-(double(data_BT_imag(9,fv,lf))*0.01+327.68))<1e-9, '哨兵A: S1 全幅/切片不一致 (%d,%d)', fv, li);
        assert(abs(TA_MWRI_imag(fv,li,9)-(S1raw(9,fv,li)*0.01+327.68))<1e-9, '哨兵A: S1 raw 定标不一致 (%d,%d)', fv, li);
        fv=sc2(k,1); li=sc2(k,2); lf=1150+li;
        assert(abs(TA_MWRI_sound(fv,li,13)-(double(data_BT_sound(13,fv,lf))*0.01+327.68))<1e-9, '哨兵A: S2 全幅/切片不一致 (%d,%d)', fv, li);
        assert(abs(TA_MWRI_sound(fv,li,13)-(S2raw(13,fv,li)*0.01+327.68))<1e-9, '哨兵A: S2 raw 定标不一致 (%d,%d)', fv, li);
    end
    assert(abs(TA_MWRI_imag(265,38,9)-241.680)<1e-6, '哨兵C: 89V 中心观测应=241.680');
    assert(abs(TA_MWRI_sound(268,34,13)-248.250)<1e-6, '哨兵C: 165.5V 中心观测应=248.250');
    assert(abs(Zenith_angle_MWRI_imag(265,38)-52.95)<0.01 && abs(Zenith_angle_MWRI_sound(268,34)-50.28)<0.01, '哨兵A: 中心天顶角不符');
    fprintf('哨兵A/C 通过 (索引/定标/位置/角度)\n');
    else
        assert(size(S1raw,1)==10&&size(S2raw,1)==16,'P3:ObservationShape','Expected 10+16 MWRI channels');
        all_times=vertcat(scene_times{:});
        fprintf('[通用场景] 输入维度/扫描时间检查通过，WRF=%s，S1/S2观测相对WRF %.2f..%.2f 分钟\n', ...
            D.wrf_time_text,1440*(min(all_times)-twrf),1440*(max(all_times)-twrf));
    end

    %% 输入资产 (hash 断言与冻结记录) ***************************************************
    P2=load(fullfile(pdir,'data','habit_lut_p2.mat'));
    L4=load(fullfile(pdir,'data','habit_lut_L4.mat'));  HL=L4.habit_lut; meta=L4.meta;
    LUT9=L4.habit_lut; GC9=L4.gcorr_lut; LUTp2=P2.habit_lut; GCp2=P2.gcorr_lut;
    frequency_bank=load(fullfile(pdir,'data','habit_lut_allfreq_v1.mat'));
    habit_mapping=struct('catalog','legacy9','internal_ids',1:9,'arts_ids',[1 29 33 8 28 22 18 20 21]);
    catalog_assets={};
    if habit_count==34
        bankfile=fullfile(pdir,'data','habit_lut_arts34_v1.mat');
        catalogfile=[bankfile '.json'];
        catalog=jsondecode(fileread(catalogfile));
        assert(catalog.passed&&strcmp(catalog.lut_md5,p3_file_md5(bankfile)),'P3:H34BankChanged','H34 LUT differs from verified catalog');
        frequency_bank=load(bankfile);
        assert(isequal(frequency_bank.meta.arts_ids(:)',[1 29 33 8 28 22 18 20 21 2 3 4 5 6 7 9 10 11 12 13 14 15 16 17 19 23 24 26 27 30 31 32 34 36]));
        LUT9=zeros(size(frequency_bank.habit_lut,1),47,34);GC9=zeros(size(LUT9,1),15,34);
        LUT9(:,1:2,:)=frequency_bank.habit_lut(:,1:2,:);
        for ni=1:5
            node=find(frequency_bank.freqs5==L4.freqs5(ni));assert(isscalar(node));
            LUT9(:,2+(ni-1)*9+(1:9),:)=frequency_bank.habit_lut(:,2+(node-1)*9+(1:9),:);
            GC9(:,(ni-1)*3+(1:3),:)=frequency_bank.gcorr_lut(:,(node-1)*3+(1:3),:);
        end
        HL=LUT9;meta=frequency_bank.meta;meta.freqs5=L4.freqs5;
        habit_mapping=struct('catalog','ARTS34_v1','internal_ids',1:34,'arts_ids',meta.arts_ids);
        catalog_assets={bankfile,catalogfile,rt_policy.manifest, ...
            fullfile(pdir,'mex',[rt_policy.reference_kernel '.' mexext])};
    end
    selection_ids=p3_habit_family_ids(habit_mapping.arts_ids,habit_family);
    if ~strcmp(habit_family,'all')
        assert(habit_count==34&&strcmp(physics_mode,'MPH'),'P3:HabitFamily','Family experiments require the full H34 MPH bank');
        habit_mapping.selection_family=habit_family;
        habit_mapping.seg4_candidate_ids=selection_ids;
        habit_mapping.seg4_candidate_arts_ids=habit_mapping.arts_ids(selection_ids);
        HL=HL(:,:,selection_ids);meta.nbin=meta.nbin(selection_ids);
    end
    source_meta.habit_mapping=habit_mapping;
    frequency_validation=[];
    if ~high_reference_online
        frequency_validation=load(fullfile(pdir,'results','all_high_frequency_regression_v1.mat'),'report');
    end
    MP=load(fullfile(pdir,'data','habit_selection_map_L3.mat')); map=MP.map;
    AB=load(fullfile(pdir,'data','p3_psd_branch_audit.mat')); tab=AB.tab;
    F5=load(fullfile(pdir,'data','fastem_5.mat')); fff=fieldnames(F5); f5=F5.(fff{1});
    if legacy_scene
    CC=load(fullfile(pdir,'data','obschain_cache_v1.mat')); C=CC.C;
    S=load(fullfile(pdir,'data','abcd_inputs.mat'),'atmosphere_inputs','atmos_param','Lat','Long');
    atmi=S.atmosphere_inputs; apS=S.atmos_param;
    assert(isequal(double(S.Lat),Lat_MWRI_sound)&&isequal(double(S.Long),Long_MWRI_sound), ...
        'P3:GeometryCache','S2 atmosphere cache grid does not match the current HDF');
    else
        C=struct('obs',struct('Lat',Lat_MWRI_sound,'Lon',Long_MWRI_sound, ...
            'Zen',Zenith_angle_MWRI_sound,'t_line_utc',scene_times{2},'SatFlag',scene_satflags{2}));
        atmi=[];apS={};
    end
    sel_map=zeros(4,11);     % seg2 沿用 L3 已验证规则 (冻结, 不因预览调整)
    sel_map(1,:)=[1,1,map.seg2_edges(1),map.seg2_habit(1),map.seg2_habit(2),0, ...
      0,map.seg2_fallback,map.seg2_valid(1),map.seg2_valid(2),0];
    sel_map(2,:)=[0,2,map.seg4_edges(1),map.seg4_habit(1),map.seg4_edges(2),map.seg4_habit(2), ...
      map.seg4_habit(3),map.seg4_fallback,map.seg4_valid(1),map.seg4_valid(2),map.seg4_rho_rime_thr];
    sel_map(3,:)=[2,2,map.ensemble_seg2(1),map.ensemble_seg2(2),0,0, ...
      map.ensemble_seg2_habit(1),map.ensemble_seg2_habit(2),0,0,0];
    sel_map(4,:)=[2,2,map.ensemble_seg4(1),map.ensemble_seg4(2),0,0, ...
      map.ensemble_seg4_habit(1),map.ensemble_seg4_habit(2),0,0,0];
    THR_COV=0.5; THR_MPSD=0.5; TIE_REL=1e-6;    % v2 冻结阈值/并列 (不因预览调整)
    LUT_nodes=sort(meta.freqs5)/1e9;             % [89 165.5 176.31 179.91 181.31] GHz
    if habit_count==34,h1=p3_file_md5(bankfile);else,h1=p3_file_md5(fullfile(pdir,'data','habit_lut_L4.mat'));end
    h2=p3_file_md5(fullfile(pdir,'mex',[mex_function '.mexa64']));
    h3=p3_file_md5(fullfile(pdir,'data','p3_seg4_freeze_v2.mat'));
    fprintf('[0] L4 LUT md5=%s | MPH mex md5=%s | v2 冻结 md5=%s\n', h1, h2, h3);
    if legacy_scene
        % Preserve historical metadata and frozen input path exactly.
        scene_times={C.obs.t_line_utc,C.obs.t_line_utc};scene_satflags={C.obs.SatFlag,C.obs.SatFlag};
    end
    tline=scene_times{2};SatF=scene_satflags{2};
    t0=tic;

    %% 通道路由 (频率覆盖声明: 不以远频率替代冒充) ****************************************
    % ch9:  89V (S1 组, 真实 S1 定位/天顶角; helper 大气同正式基线路径)
    % ch23: 165.5±0.75V (S2 组, abcd 原生网格; 两边带中心近似, LUT 最近节点 165.5, 差 0.75 GHz)
    % ch26: 183.31±7.0V (S2 组; 边带 176.31 恰为 LUT 节点 -> 有效;
    %       190.31 > LUT 最大节点 181.31 -> 排除, 通道不合成, 不以 181.31 冒充)
    CH=p3_all_channel_routes(MWRI_frequency_channel);
    % 全分辨率: step 1, 全部 492 fov x 100 线像元
    for ci=1:numel(CH)
        nfe=numel(CH(ci).freqs)-numel(CH(ci).skip_sb);
        stp=1;
        CH(ci).step=stp; CH(ci).fovs=1:stp:nfov; CH(ci).lins=1:stp:nline;
        if ~isempty(fov_subset), CH(ci).fovs=fov_subset; end
        if ~isempty(line_subset), CH(ci).lins=line_subset; end
        validateattributes(CH(ci).fovs,{'numeric'},{'vector','integer','>=',1,'<=',nfov});
        validateattributes(CH(ci).lins,{'numeric'},{'vector','integer','>=',1,'<=',nline});
        fprintf('ch%d: %d fov x %d 线 = %d 像元 x %d 边带\n', ...
            CH(ci).ch, numel(CH(ci).fovs), numel(CH(ci).lins), ...
            numel(CH(ci).fovs)*numel(CH(ci).lins), nfe);
    end

    %% PartII. 大气读取 (S1 helper 向量化一次; S2 abcd 原生) ****************************
    txtdir = fullfile(pdir,'data','wrf_txt');
    scene_input_cache=''; % Derived caches do not participate in the physical input identity.
    % Content-address all actual inputs, MATLAB code and native executables.
    assets={MWRI_filename,WRFfile,fullfile(pdir,'data','abcd_inputs.mat'), ...
        fullfile(pdir,'data','obschain_cache_v1.mat'),fullfile(pdir,'data','p3_psd_branch_audit.mat'), ...
        fullfile(pdir,'data','habit_selection_map_L3.mat'),fullfile(pdir,'data','p3_seg4_freeze_v2.mat'), ...
        fullfile(pdir,'data','habit_lut_L4.mat'),fullfile(pdir,'data','habit_lut_p2.mat'), ...
        fullfile(pdir,'data','fastem_5.mat'),fullfile(pdir,'mex',[mex_function '.mexa64']), ...
        fullfile(pdir,'mex','mex_matlab_fastem6.mexa64'),fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_L3.mexa64'), ...
        fullfile(pdir,'data','habit_lut_allfreq_v1.mat'), ...
        fullfile(pdir,'mex',[low_mex '.mexa64']), ...
        fullfile(pdir,'data','region_baseline_v1.manifest'),mfilename('fullpath')};
    assets{end}=[assets{end} '.m'];
    assets=[assets catalog_assets];
    if rt_policy.trial
        assets{end+1}=fullfile(pdir,'mex',[rt_policy.kernel '.' mexext]);
        assets{end+1}=rt_policy.manifest;
    end
    if ~high_reference_online
        assets{end+1}=fullfile(pdir,'results','all_high_frequency_regression_v1.mat');
    end
    assets{end+1}=fullfile(pdir,'results','speed123_native_v1.json');
    assets{end+1}=fullfile(pdir,'logs','speed123_user_approval_20261017.json');
    dirs={fullfile(pdir,'functions','*.m'),fullfile(pdir,'functions','vendor','*.m'),fullfile(txtdir,'*.txt')};
    for di=1:numel(dirs)
        ff=dir(dirs{di});for fi=1:numel(ff),assets{end+1}=fullfile(ff(fi).folder,ff(fi).name);end
    end
    if ~legacy_scene
        old_scene_assets={fullfile(pdir,'data','abcd_inputs.mat'),fullfile(pdir,'data','obschain_cache_v1.mat'), ...
            fullfile(pdir,'data','region_baseline_v1.manifest')};
        legacy_txt=dir(fullfile(txtdir,'*.txt'));
        for fi=1:numel(legacy_txt),old_scene_assets{end+1}=fullfile(legacy_txt(fi).folder,legacy_txt(fi).name);end
        assets=setdiff(assets,old_scene_assets);assets=[assets D.assets];
    end
    extra=dir(fullfile(pdir,'functions','sealand','*.m'));
    for k=1:numel(extra),assets{end+1}=fullfile(extra(k).folder,extra(k).name);end
    assets=[assets {fullfile(telsem_root,'manifest.json'),fullfile(telsem_root,'telsem_batch_v1'), ...
        fullfile(telsem_root,'correlations'),fullfile(telsem_root,'telsem2','mod_mwatlas_m2.F90')}];
    dv=datevec(vertcat(scene_times{:}));
    for mm=unique(dv(:,2))',assets{end+1}=fullfile(telsem_root,sprintf('ssmi_mean_emis_climato_%02d_cov_interpol_M2',mm));end
    assets=sort(unique(assets));asset_hashes=cell(numel(assets),2);
    for ai=1:numel(assets),asset_hashes(ai,:)={assets{ai},p3_file_md5(assets{ai})};end
    input_identity=p3_hash_value(asset_hashes);
    if legacy_scene
    expected_cache={MWRI_filename,C.meta.md5.hdf;fullfile(pdir,'data','abcd_inputs.mat'),C.meta.md5.abcd; ...
        fullfile(pdir,'data','p3_psd_branch_audit.mat'),C.meta.md5.tab};
    for ei=1:size(expected_cache,1)
        got=asset_hashes{strcmp(asset_hashes(:,1),expected_cache{ei,1}),2};expected=expected_cache{ei,2};
        assert(strcmp(got,expected(1:32)),'P3:StaleS2Cache','Rebuild paired S2/observation caches for changed input %s',expected_cache{ei,1});
    end
    manifest_text=fileread(fullfile(pdir,'data','region_baseline_v1.manifest'));
    expected_wrf=regexp(manifest_text,'P3 wrfout[^\n]*?([a-f0-9]{32})','tokens','once');
    assert(strcmp(asset_hashes{strcmp(asset_hashes(:,1),WRFfile),2},expected_wrf{1}), ...
        'P3:StaleWRFCache','WRF differs from the frozen S2 cache provenance; rebuild paired caches');
    end
    run_config=struct('scene',date,'slc',slc,'physics',physics_mode,'mex',mex_function, ...
        'channels',MWRI_frequency_channel,'beam',flag_beam_convolve, ...
        'fov_subset',fov_subset,'line_subset',line_subset, ...
        'thresholds',[THR_COV THR_MPSD TIE_REL],'input_identity',input_identity,'label',run_label, ...
        'keep_worker_pool',logical(keep_worker_pool),'native_diag_memory',logical(native_diag_memory), ...
        'optical_dd_um',optical_dd_um,'selection_dd_um',selection_policy.selection_dd_um, ...
        'selection_refinement_dd_um',selection_policy.refinement_dd_um,'selection_policy',selection_policy, ...
        'low_frequency_backend',low_mex,'low_phase_matrix',0,'routes',CH, ...
        'high_reference_online',logical(high_reference_online),'speed_policy',speed_policy, ...
        'use_tb_cache',logical(use_tb_cache),'scene_inputs',D.identity,'cache_layout',3, ...
        'surface',surface_identity,'allow_telsem_angle_extrapolation',logical(allow_telsem_angle_extrapolation), ...
        'storage_layout','single_mat_memory_v1', ...
        'rt_profile',rt_profile,'rt_num_streams',rt_num_streams,'habit_mapping',habit_mapping);
    run_config.mie_table_cache_identity=rt_policy.table_cache_identity;
    run_config.cloud_psd='original_exponential';run_config.rain_psd='original_exponential';
    run_config.load_balance='seed42_shuffle_restore_v1';
    run_identity=p3_hash_value(run_config);
    fprintf('[identity] inputs=%s run=%s mode=%s physics=%s\n',input_identity,run_identity,mode,physics_mode);
    if habit_count==34
        if strcmp(habit_family,'all'),result_suffix='_G34';else,result_suffix=['_' habit_family];end
    else
        result_suffix='';
    end
    if capture_rt_fixture
        output_dir=fullfile(pdir,'tests','tb_only_artifacts',run_identity);
    elseif ~isempty(fov_subset)||~isempty(line_subset)
        output_dir=fullfile(pdir,'results','subsets',date,run_identity);
    else
        output_dir=D.folder;
    end
    if ~isempty(experiment_output_dir)
        output_dir=char(java.io.File(experiment_output_dir).getCanonicalPath());
        assert(startsWith(output_dir,[pdir filesep]),'P3:ExperimentOutput','Experiment output must stay inside Pro');
    end
    TB_filename=fullfile(output_dir,sprintf('DOTLRT_TB_%s_%s%s.mat',date,physics_mode,result_suffix));
    scene_TB='';if isempty(fov_subset)&&isempty(line_subset),scene_TB=TB_filename;end
    store_reused=false;
    if strcmp(mode,'continue')&&reuse_complete_result&&flag_save==1
        store_reused=p3_tb_product('reuse',TB_filename,run_identity);
        if store_reused
            load(TB_filename);
            fprintf('[结果复用] 单文件校验通过，本次新增0 RT：%s\n',TB_filename);
            continue;
        end
    end
    if flag_save==1
        assert(~isfile(TB_filename)||strcmp(mode,'overwrite'),'P3:ProductExists','Preserve existing result: %s',TB_filename);
    end
    scratchroot='';native_root='';
    try
    if ~legacy_scene && any([CH.grp]==2)
        px2=[];for ci=find([CH.grp]==2),[F2,L2]=ndgrid(CH(ci).fovs,CH(ci).lins);px2=[px2;F2(:) L2(:)];end %#ok<AGROW>
        px2=unique(px2,'rows');
        [S,Q2]=p3_sealand_scene(D,W,Lat_MWRI_sound,Long_MWRI_sound,px2,dataset);
        surface_fields{2}=p3_sealand_prepare(Q2,Lat_MWRI_sound,Long_MWRI_sound,scene_times{2},px2, ...
            unique([CH([CH.grp]==2).freqs]),telsem_root,allow_telsem_angle_extrapolation);
        atmi=S.atmosphere_inputs;apS=S.atmos_param;source_meta.thermodynamic_source=S.thermodynamic_source;
    end
    % Exclude WRF exterior explicitly, even if a historical cache filled it.
    wl=double(ncread(WRFfile,'XLAT'));wo=double(ncread(WRFfile,'XLONG'));
    edgeLat=[wl(:,1);wl(end,2:end)';flipud(wl(1:end-1,end));fliplr(wl(1,2:end-1))'];
    edgeLon=[wo(:,1);wo(end,2:end)';flipud(wo(1:end-1,end));fliplr(wo(1,2:end-1))'];
    targetLon=Long_MWRI_sound;
    if ~legacy_scene
        refLon=wo(1);edgeLon=refLon+mod(edgeLon-refLon+180,360)-180;
        targetLon=refLon+mod(targetLon-refLon+180,360)-180;
    end
    domain2=inpolygon(targetLon,Lat_MWRI_sound,edgeLon,edgeLat);
    if any([CH.grp]==2)
        surface_good=false(nfov,nline);ii=sub2ind([nfov nline],px2(:,1),px2(:,2));
        surface_good(ii)=surface_fields{2}.Q.valid;domain2=domain2&surface_good;
    end
    nz=60; scf=0;
    if any([CH.grp]==1)
        px1=[]; for ci=find([CH.grp]==1), [F1,L1]=ndgrid(CH(ci).fovs,CH(ci).lins); px1=[px1; F1(:) L1(:)]; end %#ok<AGROW>
        if legacy_scene,px1=[px1;265 38];end % Frozen sentinel only belongs to its original scene.
        px1=unique(px1,'rows');
        i2v=sub2ind(size(Lat_MWRI_imag),px1(:,1),px1(:,2));
        [A1,ai1,Q1]=p3_sealand_inputs(D,W,Lat_MWRI_imag(i2v),Long_MWRI_imag(i2v),dataset);
        source_meta.thermodynamic_source=A1.thermodynamic_source;
        surface_fields{1}=p3_sealand_prepare(Q1,Lat_MWRI_imag,Long_MWRI_imag,scene_times{1},px1, ...
            unique([CH([CH.grp]==1).freqs]),telsem_root,allow_telsem_angle_extrapolation);
        nn1=false(size(px1,1),1);
        for cc=[1 2 4 5 6 7 8 9 10 11 14 22]
            v=A1.ap{cc};
            if ~isempty(v) && isnumeric(v), nn1=nn1|any(~isfinite(reshape(v,[],size(v,3))),2); end %#ok<AGROW>
        end
        valid1=~A1.outside & ~nn1 & surface_fields{1}.Q.valid;
        % ai1 already uses the verified land AGL surface boundary.
        assert(isequal(size(ai1),[size(px1,1) 1 60 9]), 'S1 atmosphere_inputs 尺寸不符');
        if legacy_scene
            FS=scatteredInterpolant(C.obs.Lon(:),C.obs.Lat(:),double(apS{19}(:)),'linear','nearest');
            sss1=FS(Long_MWRI_imag(i2v), Lat_MWRI_imag(i2v));
        else
            sss1=A1.ap{19};
        end
        fprintf('S1 组 helper 大气 %d 像元 (域外 %d, NaN %d, 有效 %d)\n', size(px1,1), nnz(A1.outside), nnz(nn1), nnz(valid1));
    end

    % ---- 保存场景 P3 ICE 大气参数廓线 (59 层; 足迹卷积后; 成像+探测) ----
    if flag_save && isempty(fov_subset) && isempty(line_subset)
        atmos_filename=fullfile(D.folder,sprintf('P3_Atmos_%s.mat',date));
        spacing_km=[2.20 11.64];                 % FOV(沿轨) x 扫描线(交轨) 像元间距
        fwhm_imag_km=[5 8]; fwhm_sound_km=[4 7]; % 89 GHz / 183 GHz 代表足迹
        hydvars={'RWC','CWC','PICE','PNICE','QIR','QIB'};
        apslots=[8 6 7 9 10 22];                 % QRAIN,QCLOUD,QICE,QNICE,QIR,QIB
        P3atm=struct();
        % 成像组 (S1 helper 网格; A1.ap 为 px1 顺序 [np,1,59], 回填 [nfov,nline,59])
        if any([CH.grp]==1)
            i1v=sub2ind([nfov nline],px1(:,1),px1(:,2));
            for hi=1:numel(hydvars)
                fld=nan(nfov*nline,59);
                fld(i1v,:)=reshape(A1.ap{apslots(hi)},[],59);
                P3atm.([hydvars{hi} '_imag'])=reshape(fld,nfov,nline,59);
            end
            P3atm.Lat_imag=Lat_MWRI_imag; P3atm.Long_imag=Long_MWRI_imag;
        end
        % 探测组 (S2 原生网格; apS 已为 [nfov,nline,59])
        if any([CH.grp]==2)
            for hi=1:numel(hydvars)
                P3atm.([hydvars{hi} '_sound'])=apS{apslots(hi)};
            end
            P3atm.Lat_sound=Lat_MWRI_sound; P3atm.Long_sound=Long_MWRI_sound;
        end
        % 3km 足迹卷积 (与亮温波束卷积同款 2D 高斯, 逐层)
        for hi=1:numel(hydvars)
            for suf={'imag','sound'}
                fn=[hydvars{hi} '_' suf{1}];
                if isfield(P3atm,fn)
                    fwhm=fwhm_imag_km; if strcmp(suf{1},'sound'), fwhm=fwhm_sound_km; end
                    P3atm.(fn)=p3_footprint_conv(P3atm.(fn),fwhm,spacing_km);
                end
            end
        end
        P3atm=p3_atmos_enrich(P3atm,WRFfile);
        save(atmos_filename,'-struct','P3atm','-v7.3');
        clear P3atm;
        fprintf('[保存] 场景 P3 ICE 自包含廓线 (59 层, 原生/卷积冰相, 密度/层厚/高度, 成像+探测): %s\n', atmos_filename);
    end

    % ---- 进程池 (worker 独立 cwd 隔离 Fortran diag 写入) ----
    scratchroot=fullfile(pdir,'scratch',run_id);
    if ~exist(scratchroot,'dir'), mkdir(scratchroot); end
    if ~exist(fullfile(pdir,'results'),'dir'), mkdir(fullfile(pdir,'results')); end   % 冻结/结果写入前确保目录存在
    cdir=fullfile(scratchroot,'client');
    if ~exist(cdir,'dir'), mkdir(cdir); end
    mie_cache_root=fullfile(pdir,'scratch','softmie_tables_v1',rt_policy.table_cache_identity); % Same frozen particle tables for8/16 um integration
    if ~isfolder(mie_cache_root),mkdir(mie_cache_root);end
    old_mie_env=getenv('P3_SOFTMIE_CACHE_DIR');
    mie_env_guard=onCleanup(@()setenv('P3_SOFTMIE_CACHE_DIR',old_mie_env));
    setenv('P3_SOFTMIE_CACHE_DIR',mie_cache_root);
    tb_cache_root=''; % H/V reuse is in client memory, shared with worker tasks.
    cd(cdir);           % 客户端 (哨兵/串行 RT) 的 diag 也落在 scratch 内, 不污染启动目录
    if flag_parallel
        [pool,native_root]=p3_worker_pool(pdir,scratchroot,num_workers,input_identity,keep_worker_pool,native_diag_memory);
        ef=parfevalOnAll(@setenv,0,'P3_SOFTMIE_CACHE_DIR',mie_cache_root);wait(ef);
        for ek=1:numel(ef),if ~isempty(ef(ek).Error),rethrow(ef(ek).Error);end,end
        native_dir_guard=onCleanup(@()p3_cleanup_native_dir(native_root));
    end

    %% PartIIb. 预处理 (PSD 重建 + v2 逐层选择, 并行; prep 缓存按 grp 共享) **************
    % prep 缓存按组共享: 仅当大气输入/位置/时间/规则版本一致时复用; S1/S2 不误共享;
    % ch23/ch26 同 S2 输入共享同一 prep (p3in/seg4id 与频率无关)
    runbase=sprintf('%s_%s_%s',date,physics_mode,run_id);
    prep_memory=containers.Map('KeyType','char','ValueType','any');selrows=cell(0,14);
    selection_row_count_total=0;
    compact_diagnostics=~logical(retain_run_diagnostics)&&~logical(pin_result);
    frozen_choices=struct('key',{},'group',{},'path',{},'fov',{},'line',{},'seg4ids',{},'valid',{});
    selnames={'ch','fov','line','level','Frime','rho_rime', ...
        'choice_habit','choice_r_s4a','choice_cov_s4a','flag_fallback','min_M_rho_psd_s4a', ...
        'M2_M_rho_psd_s4a','Mall_s4a_kgm3','dhi_m'};
    for ci=1:numel(CH)
        ch=CH(ci).ch; grp=CH(ci).grp;
        [Fv,Lv]=ndgrid(CH(ci).fovs,CH(ci).lins); fv=Fv(:); li=Lv(:);
        np=numel(fv);
        prep_identity=struct('schema',5,'inputs',input_identity,'group',grp,'path',CH(ci).path,'fov',fv,'line',li, ...
            'thresholds',[THR_COV THR_MPSD TIE_REL],'selection_policy',selection_policy, ...
            'seg4_candidate_ids',selection_ids);
        phash=p3_hash_value(prep_identity);
        pcfile=phash; % In-memory identity, never a filename.
        isnew=false;
        if isKey(prep_memory,phash)
            P3=prep_memory(phash);
        elseif strcmp(CH(ci).path,'HG')
            % Original HG optics need densities only; no P3 PSD/habit selection.
            if grp==1
                [found,j]=ismember([fv li],px1,'rows');assert(all(found));okp=valid1(j);
            else
                ix=sub2ind([nfov nline],fv,li);okp=domain2(ix);
                for zz=1:60
                    for aa=1:9
                        vv=atmi(:,:,zz,aa);okp=okp&isfinite(vv(ix));
                    end
                end
            end
            SEL=array2table(zeros(0,14),'VariableNames',selnames);
            P3=struct('np',np,'fv',fv,'li',li,'p3inA',zeros(1,60,5), ...
                'seg4ids',zeros(60,1),'okp',okp,'grp',grp,'step',CH(ci).step,'SEL',SEL);
        else
            % ---- 任务输入构建 (索引级, 串行) ----
            taskIn=cell(np,1);
            for i=1:np
                if grp==1
                    j=find(px1(:,1)==fv(i)&px1(:,2)==li(i),1);
                    taskIn{i}=struct('fv',fv(i),'li',li(i), ...
                        'T59',squeeze(ai1(j,1,2:60,3)),'p59',squeeze(ai1(j,1,2:60,2))*100, ...
                        'q59',map60(A1.ap{7}(j,1,:)),'N59',map60(A1.ap{9}(j,1,:)), ...
                        'qr59',map60(A1.ap{10}(j,1,:)),'br59',map60(A1.ap{22}(j,1,:)), ...
                        'qv59',map60(A1.ap{5}(j,1,:)), ...
                        'tsk',A1.ap{14}(j),'u10',A1.ap{12}(j),'v10',A1.ap{13}(j),'sss',sss1(j), ...
                        'ok',valid1(j));
                else
                    vv=squeeze(atmi(fv(i),li(i),:,:));
                    okv=domain2(fv(i),li(i)) && all(isfinite(vv(:)));
                    taskIn{i}=struct('fv',fv(i),'li',li(i), ...
                        'T59',squeeze(atmi(fv(i),li(i),2:60,3)),'p59',squeeze(atmi(fv(i),li(i),2:60,2))*100, ...
                        'q59',map60(apS{7}(fv(i),li(i),:)),'N59',map60(apS{9}(fv(i),li(i),:)), ...
                        'qr59',map60(apS{10}(fv(i),li(i),:)),'br59',map60(apS{22}(fv(i),li(i),:)), ...
                        'qv59',map60(apS{5}(fv(i),li(i),:)), ...
                        'tsk',apS{14}(fv(i),li(i)),'u10',apS{12}(fv(i),li(i)),'v10',apS{13}(fv(i),li(i)),'sss',apS{19}(fv(i),li(i)), ...
                        'ok',okv);
                end
            end
            % ---- 并行/串行 prep ----
            for i=1:np
                taskIn{i}.surface=p3_sealand_pixel(surface_fields{grp},fv(i),li(i),CH(ci).freqs);
            end
            p3inA=zeros(np,60,5); seg4ids=zeros(60,np); okp=false(np,1); srch=cell(np,1);
            if flag_parallel
                parfor i=1:np
                    oi=mph_prep_px(taskIn{i},HL,meta,tab,THR_COV,THR_MPSD,TIE_REL,selection_dd);
                    p3inA(i,:,:)=reshape(oi.p3in,1,60,5); srch{i}=oi.sr;
                end
            else
                for i=1:np
                    oi=mph_prep_px(taskIn{i},HL,meta,tab,THR_COV,THR_MPSD,TIE_REL,selection_dd);
                    p3inA(i,:,:)=reshape(oi.p3in,1,60,5); srch{i}=oi.sr;
                end
            end
            for i=1:np
                t=taskIn{i};okp(i)=t.ok && all(isfinite([t.T59;t.p59;t.q59;t.N59;t.qr59;t.br59;t.qv59])) && all(t.T59>0) && all(t.p59>0) && isfinite(t.tsk) && (t.surface.type==2 || all(isfinite([t.u10 t.v10 t.sss]))) && all(isfinite(reshape(p3inA(i,:,:),[],1)));
            end
            P3=struct('np',np,'fv',fv,'li',li,'p3inA',p3inA,'seg4ids',seg4ids,'okp',okp,'grp',grp,'step',CH(ci).step);
            % 仅将 dd/4 与 SEL 完成后的最终版本放入内存复用。
            % 中断后重新构建，不生成场景预处理文件。
            fprintf('  [prep] grp%d %d 像元 PSD+筛选完成（仅内存）\n',grp,np);
            isnew=true;
        end
        if isnew
            % ---- 本通道 SEL 表 + dd/4 加密 (客户端) ----
            selrows=p3_collect_selection_rows(selrows,srch,ch);
            mch=[selrows{:,1}]==ch;
            if any(mch)
                SEL=cell2table(selrows(mch,:),'VariableNames',selnames); %#ok<AGROW>
            else
                SEL=array2table(zeros(0,14),'VariableNames',selnames);
            end
            [SEL,refine_stats]=p3_refine_selection_cached(P3,SEL,HL,meta,THR_COV,THR_MPSD,TIE_REL,flag_parallel,refinement_dd);
            fprintf('ch%d: dd/4 check %d layers, unstable fallback %d layers, %.3f seconds\n', ...
                ch,refine_stats.checked,refine_stats.unstable,refine_stats.seconds);
            if ~strcmp(habit_family,'all')
                chosen=isfinite(SEL.choice_habit);
                SEL.choice_habit(chosen)=reshape(selection_ids(SEL.choice_habit(chosen)),[],1);
            end
            P3=p3_finalize_selection(P3,SEL);
        end
        % Always freeze the final post-dd/4 table, including newly built caches.
        prep_memory(phash)=P3;
        if ~isempty(selrows),selrows=selrows([selrows{:,1}]~=ch,:);end
        SELc=P3.SEL;SELc.ch=repmat(ch,height(SELc),1);
        selection_row_count_total=selection_row_count_total+height(SELc);
        if compact_diagnostics,selrows=cell(0,14);else,selrows=[selrows;table2cell(SELc)];end %#ok<AGROW>
        CH(ci).prepcache=pcfile; CH(ci).phash=phash;
        if compact_diagnostics && ~any(strcmp({frozen_choices.key},phash))
            frozen_choices(end+1)=struct('key',phash,'group',grp,'path',CH(ci).path, ...
                'fov',P3.fv,'line',P3.li,'seg4ids',P3.seg4ids,'valid',P3.okp); %#ok<AGROW>
        end
        if isnew, tag='新建+dd/4'; else, tag='复用缓存'; end
        fprintf('ch%d: prep 就绪 (%d 像元, 有效 %d, %s)\n', ch, np, nnz(P3.okp), tag);
    end
    % ---- 冻结 (RT 前; 每 run 独立文件, 不覆盖旧 freeze) ----
    freeze=struct();
    freeze.version=3; freeze.run_identity=run_identity; freeze.asset_hashes=asset_hashes; freeze.run_config=run_config;
    freeze.date=datestr(now,'yyyy-mm-dd HH:MM:SS');
    freeze.scene=date; freeze.slc=slc;
    freeze.runbase=runbase;
    freeze.note=sprintf(['整场景 P3 冻结 (物理模式 %s; 共用 PSD/最终 seg4 选择缓存; 阈值/并列/回退同 v2; ' ...
        'dd/4 同区域口径; 不因 TB/O-B 调整)。并行=%d workers=%d。频率覆盖限制见 CH 路由。'], ...
        physics_mode, flag_parallel, num_workers);
    freeze.thresholds=struct('cov_min',THR_COV,'M_rho_psd_max',THR_MPSD,'tie_rel',TIE_REL);
    freeze.tiebreak={'min M_rho_psd_s4a','|r_s4a-1|','cov_frac_s4a','L4 库序号'};
    freeze.LUT_md5=h1; freeze.mex_md5=h2; freeze.freeze_v2_md5=h3;
    freeze.LUT_nodes=LUT_nodes;freeze.habit_mapping=habit_mapping;
    freeze.inputs=struct('hdf',MWRI_filename,'wrf',WRFfile,'txtdir',txtdir, ...
        'abcd',fullfile(pdir,'data','abcd_inputs.mat'),'obschain_cache',fullfile(pdir,'data','obschain_cache_v1.mat'));
    if ~legacy_scene
        freeze.inputs=struct('hdf',MWRI_filename,'wrf',WRFfile,'thermo_files',{D.thermo_files}, ...
            'salinity_file',D.salinity_file,'sea_salinity',D.sea_salinity,'scene_input_cache',scene_input_cache);
    end
    freeze.channels=CH;
    if isempty(selrows)
        freeze.sel=array2table(zeros(0,14),'VariableNames',{'ch','fov','line','level','Frime','rho_rime', ...
            'choice_habit','choice_r_s4a','choice_cov_s4a','flag_fallback','min_M_rho_psd_s4a', ...
            'M2_M_rho_psd_s4a','Mall_s4a_kgm3','dhi_m'});
    else
        freeze.sel=cell2table(selrows,'VariableNames',{'ch','fov','line','level','Frime','rho_rime', ...
            'choice_habit','choice_r_s4a','choice_cov_s4a','flag_fallback','min_M_rho_psd_s4a', ...
            'M2_M_rho_psd_s4a','Mall_s4a_kgm3','dhi_m'});
    end
    if compact_diagnostics
        freeze=p3_compact_freeze(freeze,frozen_choices);freeze.selection_row_count=selection_row_count_total;
    end
    freeze_mat='';freeze_relative=''; % Selection/source data are embedded in the final MAT.
    fprintf('[习性记录] 已整理到内存，准备并入最终亮温MAT；准备用时 %.0f s\n',toc(t0));

    %% PartIII. 哨兵 (L3 mex, 按本 run 通道组执行; RT 单列) ******************************
    n_sentinel=0;
    if legacy_scene
    n_sentinel=double(any([CH.grp]==1))+2*double(any([CH.grp]==2));
    fprintf('\n=== 哨兵: 冻结 L3 复现基线中心 (按本 run 通道组, RT 单列) ===\n');
    if any([CH.grp]==1)
        % 89V 中心 (S1 helper 大气; 输入与区域基线逐位同源)
        j1=find(px1(:,1)==265 & px1(:,2)==38);
        [p3in1,sfc1]=prep_px(1, squeeze(ai1(j1,1,2:60,3)), squeeze(ai1(j1,1,2:60,2))*100, ...
            map60(A1.ap{7}(j1,1,:)), map60(A1.ap{9}(j1,1,:)), map60(A1.ap{10}(j1,1,:)), ...
            map60(A1.ap{22}(j1,1,:)), map60(A1.ap{5}(j1,1,:)), ...
            A1.ap{14}(j1), A1.ap{12}(j1), A1.ap{13}(j1), sss1(j1), 89, f5, tab);
        o=cell(1,8);
        [o{1:8}]=mex_matlab_mrt_P3ICE_L3(orbit_height,Zenith_angle_MWRI_imag(265,38),1,[89 0 0 200 0.05], ...
            num_streams,num_surface_angles,squeeze(sfc1(1,:,:)),nz,squeeze(ai1(j1,1,:,:)),scf,1,p3in1,1,LUTp2,GCp2,[1 0 0 0],sel_map);
        tb89=o{1}(2);   % o{1}=[H V] (mrt.f90: jpol=1,2 -> horizontal,vertical)
        assert(abs(tb89-127.855881836534)<=0.05, '哨兵 89V 中心复现失败: %.6f', tb89);
        fprintf('哨兵 89V 通过: %.6f (基线 127.855882)\n', tb89);
    end
    if any([CH.grp]==2)
        % 165.5V 中心 (S2 abcd 原生网格)
        [p3in2,sfc2]=prep_px(2, squeeze(atmi(268,34,2:60,3)), squeeze(atmi(268,34,2:60,2))*100, ...
            map60(apS{7}(268,34,:)), map60(apS{9}(268,34,:)), map60(apS{10}(268,34,:)), ...
            map60(apS{22}(268,34,:)), map60(apS{5}(268,34,:)), ...
            apS{14}(268,34), apS{12}(268,34), apS{13}(268,34), apS{19}(268,34), [164.75 166.25], f5, tab);
        tbv=zeros(2,1); frs165=[164.75 166.25];
        for jj=1:2
            [o{1:8}]=mex_matlab_mrt_P3ICE_L3(orbit_height,Zenith_angle_MWRI_sound(268,34),1,[frs165(jj) 0 0 200 0.05], ...
                num_streams,num_surface_angles,squeeze(sfc2(jj,:,:)),nz,squeeze(atmi(268,34,:,:)),scf,1,p3in2,1,LUTp2,GCp2,[1 0 0 0],sel_map);
            tbv(jj)=o{1}(2);
        end
        assert(abs(mean(tbv)-154.899716818476)<=0.01, '哨兵 165.5V 中心复现失败: %.6f', mean(tbv));
        fprintf('哨兵 165.5V 通过: %.6f (基线 154.899717)\n', mean(tbv));
    end

    %% PartIV. RT (MPH mex; 按像元分块 parfor; 每通道完成即出图) **************
    end % legacy_scene: generic scenes use structural/physical checks, not old numeric sentinels.
    TbMap=nan(nfov,nline,26); TbMap_raw=nan(nfov,nline,26);
    invalid_reason=repmat(uint16(512),nfov,nline,26);
    TbMap_sb=struct(); valid_mask=zeros(nfov,nline,26); valid_mask_raw=false(nfov,nline,26); beam_meta=struct();
    Bias_OMB=nan(26,1); RMSE_OMB=nan(26,1);
    rt_start=tic;
    nrt=0; ncache_hits=0; nretry=0; nfail=0; backend_choices=struct();
    if capture_rt_fixture,captured_rt_fixture=cell(1,numel(CH));end
    brightness_group='';brightness_memory=containers.Map('KeyType','char','ValueType','any');
    for ci=1:numel(CH)
        ch=CH(ci).ch; grp=CH(ci).grp;
        tline=scene_times{grp};SatF=scene_satflags{grp};
        nfe=numel(CH(ci).freqs)-numel(CH(ci).skip_sb);
        P3=prep_memory(CH(ci).phash);
        np=P3.np; fv=P3.fv; li=P3.li;
        fprintf('\n=== RT ch%d %s (grp%d, %d 像元 x %d 边带) ===\n', ch, frequency_channel{ch}, grp, np, nfe);
        if isnan(CH(ci).freqs(1)), fprintf('  通道未支持, 跳过\n'); continue; end
        % ---- 任务输入 (观测/几何/大气切片; 与 prep 同序) ----
        taskIn=cell(np,1);
        for i=1:np
            if grp==1
                j=find(px1(:,1)==fv(i)&px1(:,2)==li(i),1);
                rawv=S1raw(CH(ci).obsidx,fv(i),li(i)); obsv=TA_MWRI_imag(fv(i),li(i),CH(ci).obsidx); qav=QAs1(li(i));
                zen=Zenith_angle_MWRI_imag(fv(i),li(i)); latv=Lat_MWRI_imag(fv(i),li(i)); lonv=Long_MWRI_imag(fv(i),li(i));
                atm=squeeze(ai1(j,1,:,:));
                tskv=A1.ap{14}(j); u10v=A1.ap{12}(j); v10v=A1.ap{13}(j); sssv=sss1(j);
            else
                rawv=S2raw(CH(ci).obsidx,fv(i),li(i)); obsv=TA_MWRI_sound(fv(i),li(i),CH(ci).obsidx); qav=QAs2(li(i));
                zen=Zenith_angle_MWRI_sound(fv(i),li(i)); latv=Lat_MWRI_sound(fv(i),li(i)); lonv=Long_MWRI_sound(fv(i),li(i));
                atm=squeeze(atmi(fv(i),li(i),:,:));
                tskv=apS{14}(fv(i),li(i)); u10v=apS{12}(fv(i),li(i)); v10v=apS{13}(fv(i),li(i)); sssv=apS{19}(fv(i),li(i));
            end
            okv=(rawv>=-32766 && rawv<=32766) && qav==0 && P3.okp(i) && isfinite(zen) && zen>=0 && zen<90;
            reason='';
            if rawv<-32766 || rawv>32766, reason='raw_valid_range'; elseif qav~=0, reason='QA_Scan_Flag'; end
            if ~P3.okp(i), reason=[reason '+invalid']; end
            if ~isfinite(zen)||zen<0||zen>=90,reason=[reason '+invalid_zenith'];end
            reason=regexprep(reason,'^\+','');
            taskIn{i}=struct('key',sprintf('%d|%d|%d',ch,fv(i),li(i)),'fv',fv(i),'li',li(i), ...
                'zen',zen,'raw',rawv,'obs',obsv,'qav',qav,'SatF',SatF(li(i)),'ok',okv,'reason',reason, ...
                'lat',latv,'lon',lonv,'line',start_line+li(i)-1,'atm',atm,'tsk',tskv,'u10',u10v,'v10',v10v,'sss',sssv);
            taskIn{i}.surface=p3_sealand_pixel(surface_fields{grp},fv(i),li(i),CH(ci).freqs);
            taskIn{i}.ok=taskIn{i}.ok&&taskIn{i}.surface.valid;
            if ~taskIn{i}.surface.valid,taskIn{i}.reason=strjoin({taskIn{i}.reason,taskIn{i}.surface.reason},'+');end
            invalid_reason(fv(i),li(i),ch)=p3_sealand_reason(taskIn{i});
        end
        % ---- 本通道结果表 (无断点复用, 每通道从空开始) ----
        rows=cell(0,24);
        % ---- RT 常量 (广播) ----
        per_frequency_lut=cell(1,numel(CH(ci).freqs));per_frequency_gcorr=per_frequency_lut;
        per_frequency_backend=repmat({rt_policy.reference_kernel},1,numel(CH(ci).freqs));
        for fj=1:numel(CH(ci).freqs)
            fr=CH(ci).freqs(fj);
            if strcmp(CH(ci).path,'MPH')
                if ismember(ch,[9 10 23])
                    per_frequency_lut{fj}=LUT9;per_frequency_gcorr{fj}=GC9;
                else
                    [per_frequency_lut{fj},per_frequency_gcorr{fj}]=p3_lut_at_frequency(frequency_bank,fr);
                    if ~high_reference_online
                        rr=frequency_validation.report.frequencies;
                        rk=find(abs([rr.freq]-fr)<1e-9);assert(isscalar(rk));
                        accepted=rr(rk).lookup_accepted;
                        if any(abs(speed_policy.frequencies-fr)<1e-9)
                            accepted=rr(rk).max_abs_K<=speed_policy.maxTB && rr(rk).median_abs_K<=speed_policy.medTB;
                        end
                        if ~accepted,per_frequency_backend{fj}=online_mex;end
                    end
                end
                if high_reference_online,per_frequency_backend{fj}=online_mex;end
                if rt_policy.trial
                    assert(strcmp(per_frequency_backend{fj},rt_policy.reference_kernel),'P3:RTOnlineProfile','Candidate lacks an online fallback variant');
                    per_frequency_backend{fj}=rt_policy.kernel;
                end
            end
        end
        if strcmp(CH(ci).path,'HG')
            names=repmat({low_mex},1,numel(CH(ci).freqs));
        else
            names=per_frequency_backend;
        end
        hashes=cellfun(@(n)p3_file_md5(fullfile(pdir,'mex',[n '.mexa64'])),names,'UniformOutput',false);
        backend_choices.(sprintf('ch%d',ch))=struct('frequencies',CH(ci).freqs, ...
            'path',CH(ci).path,'polarization',CH(ci).polarization,'kernels',{names},'md5',{hashes},'streams',rt_num_streams);
        optical_hashes=cellfun(@(l,g)p3_hash_value({l,g,sel_map}),per_frequency_lut,per_frequency_gcorr,'UniformOutput',false);
        rtC=struct('ch',ch,'grp',grp,'frs',CH(ci).freqs,'skip_sb',CH(ci).skip_sb, ...
            'orbit',orbit_height,'ns',rt_num_streams,'nsa',num_surface_angles,'nz',nz,'scf',scf, ...
            'LUT9',LUT9,'GC9',GC9,'sel_map',sel_map,'f5',f5,'h2',h2,'mex_function',mex_function,'physics_mode',physics_mode, ...
            'path',CH(ci).path,'row_backend_identity',p3_hash_value(hashes),'pol_index',CH(ci).pol_index,'low_mex',low_mex,'low_hash',low_hash, ...
            'frequency_lut',{per_frequency_lut},'frequency_gcorr',{per_frequency_gcorr}, ...
            'frequency_backend',{per_frequency_backend},'kernel_hashes',{hashes},'optical_hashes',{optical_hashes}, ...
            'cache_identity',input_identity,'tb_cache_root',tb_cache_root,'mie_cache_root',mie_cache_root, ...
            'use_tb_cache',logical(use_tb_cache));
        cache_group=p3_hash_value({grp,CH(ci).path,CH(ci).freqs,names,optical_hashes,physics_mode,rt_num_streams});
        if ~strcmp(cache_group,brightness_group)
            brightness_memory=containers.Map('KeyType','char','ValueType','any');brightness_group=cache_group;
        end
        rtC.memory_seed=brightness_memory;
        if capture_rt_fixture
            captured_rt_fixture{ci}=struct('tasks',{taskIn},'P3',P3,'C',rtC);
        end
        % ---- 分块 RT (无断点缓存; 每通道从空开始) ----
        pend=(1:np)';
        nbch=ceil(numel(pend)/CHUNK);
        for b=1:nbch
            b0=(b-1)*CHUNK+1; b1=min(b*CHUNK,numel(pend)); idx=pend(b0:b1);
            stream=RandStream('mt19937ar','Seed',42);schedule=randperm(stream,numel(idx));idx=idx(schedule);
            ts=tic;
            batchCalls=zeros(numel(idx),1);batchHits=batchCalls;
            batchEntries=cell(numel(idx),1);
            batchRows=cell(numel(idx),1); % 每批重新分配，短末批不保留上一批尾部
            if flag_parallel
                parfor k=1:numel(idx)
                    i=idx(k);
                    [o,batchCalls(k),batchHits(k),batchEntries{k}]=mph_rt_px(taskIn{i}, P3.p3inA(min(i,size(P3.p3inA,1)),:,:), P3.seg4ids(:,min(i,size(P3.seg4ids,2))), rtC, tline, twrf);
                    batchRows{k}=o;
                end
            else
                for k=1:numel(idx)
                    i=idx(k);
                    [batchRows{k},batchCalls(k),batchHits(k),batchEntries{k}]=mph_rt_px(taskIn{i}, P3.p3inA(min(i,size(P3.p3inA,1)),:,:), P3.seg4ids(:,min(i,size(P3.seg4ids,2))), rtC, tline, twrf);
                end
            end
            % Return every row and cache entry to its original record index.
            [~,restore]=sort(schedule);batchRows=batchRows(restore);batchCalls=batchCalls(restore);batchHits=batchHits(restore);batchEntries=batchEntries(restore);
            for ek=1:numel(batchEntries)
                entries=batchEntries{ek};
                for ej=1:numel(entries)
                    e=entries{ej};if ~isempty(e),brightness_memory(e.key)=e.HV;end
                end
            end
            rows(end+1:end+numel(idx),:) = vertcat(batchRows{:}); %#ok<AGROW>
            rb=rows(end-numel(idx)+1:end,:);
            nrt=nrt+sum(batchCalls);ncache_hits=ncache_hits+sum(batchHits);
            nretry=nretry+sum(cell2mat(rb(:,23)));
            nfail=nfail+nnz(cell2mat(rb(:,24)));
            fprintf('  [批 %d/%d] %d 像元 %.1f s (RT 累计 %d, 重试 %d, 失败 %d, 墙钟 %.0f s)\n', ...
                b, nbch, numel(idx), toc(ts), nrt, nretry, nfail, toc(t0));
        end
        % ---- 填图 (仅本通道行; ch26 通道不合成, 仅存边带图) ----
        % rows 列: 1 key,2 ch,3 grp,4 fv,5 li,6 line_full,7 lat,8 lon,9 t,10 dt,11 zen,
        %   12 raw,13 obs,14 QA,15 SatF,16 ok,17 reason,18 tb1,19 tb2,20 tbch,21 O-B,22 md5,23 rtry,24 fl
        failed=rows([rows{:,24}]~=0,:);
        for k=1:size(failed,1),invalid_reason(failed{k,4},failed{k,5},ch)=bitor(invalid_reason(failed{k,4},failed{k,5},ch),uint16(128));end
        cr=rows([rows{:,2}]==ch & [rows{:,24}]==0,:);
        sbmap=nan(nfov,nline,numel(CH(ci).freqs));
        for r=1:size(cr,1)
            fv2=cr{r,4}; li2=cr{r,5}; ok=cr{r,16};
            sbmap(fv2,li2,1)=cr{r,18};
            if numel(CH(ci).freqs)>=2, sbmap(fv2,li2,2)=cr{r,19}; end
            if ok==1 && ~isnan(cr{r,20})
                TbMap(fv2,li2,ch)=cr{r,20}; TbMap_raw(fv2,li2,ch)=cr{r,20}; valid_mask(fv2,li2,ch)=1;
            end
        end
        TbMap_sb.(sprintf('ch%d',ch))=sbmap;
        fprintf('ch%d 完成: 通道合成有效像元 %d | 用时 %.0f s\n', ch, nnz(valid_mask(:,:,ch)), toc(t0));
        % ---- 统计 (同原程序 Bias_OMB/RMSE_OMB 26x1; 有效像元掩膜) ----
        if ch<=10, TAch=TA_MWRI_imag(:,:,ch); else, TAch=TA_MWRI_sound(:,:,CH(ci).obsidx); end
        valid_mask_raw(:,:,ch)=valid_mask(:,:,ch)==1;
        [TbMap(:,:,ch),vm,Bias_OMB(ch),RMSE_OMB(ch),bm]=p3_finalize_all_channel( ...
            TbMap_raw(:,:,ch),TAch,valid_mask_raw(:,:,ch),ch,flag_beam_convolve==1);
        valid_mask(:,:,ch)=vm; beam_meta.(sprintf('ch%d',ch))=bm;
        rr=invalid_reason(:,:,ch);lost=valid_mask_raw(:,:,ch)&~vm;rr(lost)=bitor(rr(lost),uint16(256));invalid_reason(:,:,ch)=rr;
        % ---- 出图 (原程序三面板风格: pcolor lon/lat, 观测/模拟/O-B) ----
        if flag_imaging
            if ch<=10, Lon=Long_MWRI_imag; Lat=Lat_MWRI_imag; else, Lon=Long_MWRI_sound; Lat=Lat_MWRI_sound; end
            plot_channel_MPH(ch, TAch, TbMap(:,:,ch), sbmap, Lon, Lat, [frequency_channel{ch} ' (' physics_mode ')'], CH(ci).note, ...
                ''); % Display only: final scene output remains one MAT.
        end
    end
    fprintf('\nRT 完成: 执行 %d, 重试 %d, 失败 %d | 哨兵 %d RT 单列 | 墙钟 %.1f min\n', nrt, nretry, nfail, n_sentinel, toc(t0)/60);

    %% PartV. 保存（逐通道卷积、图片与统计已在同一最终场上完成） ***********************
    disp([datestr(now,'HH:MM:SS'),' FY3G MWRI 观测与 DOTLRT-MPH 模拟亮温差异统计'])
    disp(['   频率通道    ','Bias         ','RMSE          '])
    disp([MWRI_frequency_channel(:),Bias_OMB(MWRI_frequency_channel),RMSE_OMB(MWRI_frequency_channel)])
    if flag_save == 1
        meta_out=struct('scene',date,'slc',slc,'channels',MWRI_frequency_channel, ...
            'flag_parallel',flag_parallel,'num_workers',num_workers, ...
            'scene_workspace','','storage_layout','single_mat_memory_v1','selection_storage','embedded_freeze', ...
            'retain_run_diagnostics',logical(retain_run_diagnostics),'source_meta',source_meta,'run_identity',run_identity,'asset_hashes',{asset_hashes},'run_config',run_config, ...
            'LUT_md5',h1,'mex_md5',h2,'low_mex_md5',low_hash, ...
            'backend_choices',backend_choices,'habit_mapping',habit_mapping, ...
            'frequency_backend_policy',sprintf('%s; %s; high-frequency optics %.3g um; inherited approved frequency routes retained',habit_mapping.catalog,rt_profile,optical_dd_um),'freeze_v2_md5',h3,'freeze_file',freeze_relative, ...
            'nrt',nrt,'ncache_hits',ncache_hits,'rt_wall_seconds',toc(rt_start), ...
            'speed_policy',speed_policy,'nrt_sentinel',n_sentinel,'nretry',nretry,'nfail',nfail, ...
            'time_utc',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss')), ...
            'note',sprintf('%s 冰相路径; 共用 P3 PSD; S1=全软球/S3=冻结分段规则/MPH=逐层 seg4 选择; 全新增产物仅本项目',physics_mode));
        product=struct('TbMap',TbMap,'TbMap_raw',TbMap_raw,'TbMap_sb',TbMap_sb,'valid_mask',valid_mask, ...
            'Long_MWRI_imag',Long_MWRI_imag,'Lat_MWRI_imag',Lat_MWRI_imag, ...
            'Long_MWRI_sound',Long_MWRI_sound,'Lat_MWRI_sound',Lat_MWRI_sound, ...
            'TA_MWRI_imag',TA_MWRI_imag,'TA_MWRI_sound',TA_MWRI_sound, ...
            'Bias_OMB',Bias_OMB,'RMSE_OMB',RMSE_OMB,'valid_mask_raw',valid_mask_raw, ...
            'beam_meta',beam_meta,'freeze',freeze,'meta_out',meta_out);
        product=p3_sealand_product(product,surface_fields,invalid_reason,surface_identity);
        meta_out=p3_tb_product('write',TB_filename,product,mode);
        clear product;
        fprintf('[保存] 唯一结果文件（含习性/来源/校验信息）：%s\n',TB_filename);
    end
    % Only this invocation's small native scratch needs removal; scene data were never written.
    if flag_parallel
        if keep_worker_pool
            F=parfevalOnAll(@cd,0,pdir);wait(F);
            for fk=1:numel(F),if ~isempty(F(fk).Error),rethrow(F(fk).Error);end,end
        else
            delete(gcp('nocreate'));
        end
    end
    cd(startdir);
    if flag_parallel,clear native_dir_guard;end
    rmdir(scratchroot,'s');
    toc;
    catch store_error
        % No scene cache exists to sweep; remove only this invocation's native scratch.
        try
            if flag_parallel && ~isempty(native_root)
                p3_release_worker_pool();p=gcp('nocreate');if ~isempty(p),delete(p);end
            end
            cd(startdir);
            if exist('native_dir_guard','var'),clear native_dir_guard;end
            if ~isempty(scratchroot)&&isfolder(scratchroot),rmdir(scratchroot,'s');end
        catch cleanup_error
            warning('P3:RunScratchCleanup','Scratch retained: %s',cleanup_error.message);
        end
        rethrow(store_error);
    end
end

% ============================== 局部函数 ==============================
function y=map60(x59)
y=zeros(59,1); y(1)=x59(1);
for l=2:59, y(l)=0.5*(x59(l-1)+x59(l)); end
end

function out=p3_footprint_conv(field,fwhm_km,spacing_km)
% p3_footprint_conv  逐层 2D 可分离高斯足迹卷积 (与 p3_finalize_all_channel 同款)
% field: [nfov,nline,nlev]; fwhm_km=[沿轨 交轨](km); spacing_km=[沿轨 交轨](km)
% 边界复制填充 + 有效权归一 (NaN 中心保留 NaN), 逐层执行。
sigma=fwhm_km./(2.355*spacing_km);
radius=max(1,floor(4*sigma+0.5));
x=(-radius(1):radius(1))'; y=-radius(2):radius(2);
ka=exp(-x.^2/(2*sigma(1)^2)); ka=ka/sum(ka);
kb=exp(-y.^2/(2*sigma(2)^2)); kb=kb/sum(kb); kernel=ka*kb;
[nr,nc,nl]=size(field);
ir=[ones(1,radius(1)),1:nr,nr*ones(1,radius(1))];
ic=[ones(1,radius(2)),1:nc,nc*ones(1,radius(2))];
out=nan(nr,nc,nl);
for l=1:nl
    f=field(:,:,l); valid=isfinite(f);
    if ~any(valid(:)), continue; end
    v=f; v(~valid)=0;
    w=conv2(double(valid(ir,ic)),kernel,'valid');
    tmp=conv2(v(ir,ic),kernel,'valid')./max(w,realmin);
    tmp(~valid)=NaN;
    out(:,:,l)=tmp;
end
end

function out=mph_prep_px(t,HL,meta,tab,THR_COV,THR_MPSD,TIE_REL,selection_dd)
% mph_prep_px  单像元预处理 (P3 一致 PSD 重建 + v2 逐层 seg4 选择; 与串行路径同源)
if ~t.ok
    out=struct('p3in',zeros(60,5),'sr',{cell(0,13)});return;
end
Rr=P3_PSD_reconstruct(t.q59,t.N59,t.qr59,t.br59,t.T59,t.p59,t.qv59, ...
    zeros(59,1),zeros(59,1),zeros(59,1),zeros(59,1),tab,struct('check_numeric_integrals',false),NaN(59,1));
p3in=zeros(60,5); kk=find(Rr.ok);
p3in(kk+1,1)=Rr.mu(kk); p3in(kk+1,2)=Rr.lam(kk); p3in(kk+1,3)=Rr.n0_mass(kk).*Rr.rho_dry(kk);
p3in(kk+1,4)=Rr.Frime(kk); p3in(kk+1,5)=Rr.rho_rime(kk);
B=p3_seg4_select_col_cached(t.fv,t.li,p3in,HL,meta,THR_COV,THR_MPSD,TIE_REL,selection_dd);
sr=cell(height(B),13);
for r=1:height(B)
    sr(r,:)={t.fv,t.li,B.level(r),B.Frime(r),B.rho_rime(r),B.choice_habit(r),B.choice_r_s4a(r), ...
        B.choice_cov_s4a(r),B.flag_fallback(r),B.min_M_rho_psd_s4a(r),B.M2_M_rho_psd_s4a(r), ...
        B.Mall_s4a_kgm3(r),B.dhi_m(r)};
end
out=struct('p3in',p3in,'sr',{sr});
end

function [row,native_calls,cache_hits,entries]=mph_rt_px(t,p3in,seg4id,rtC,tline,twrf)
% mph_rt_px  单像元 RT (MPH mex; 两边带同任务顺序计算, 复用该柱 PSD/habit 选择;
%   地表发射率逐频逐角显式映射; 返回 24 列 rows 行; 数值路径与串行逐位一致)
p3in=reshape(p3in,60,5); seg4id=reshape(seg4id,60,1);
tbv=nan(1,numel(rtC.frs));rtry=0;fl=0;native_calls=0;cache_hits=0;entries={};
if t.ok
    if t.surface.type==1,required=[t.tsk t.u10 t.v10 t.sss t.zen];else,required=[t.tsk t.zen];end
    assert(all(isfinite(required)),'P3:InvalidSurface','Nonfinite required surface/angle');
    for att=1:2
        try
            [tbv,native_calls,cache_hits,entries]=p3_sealand_cached_brightness(t,p3in,seg4id,rtC);
            if att==2,rtry=1;end
            break;
        catch ME
            if att==2,fl=1;warning('P3:RTFailure','%s: %s',t.key,ME.message);end
            pause(2);
        end
    end
end
if fl, tbv(:)=NaN; end
% 通道合成: 单频直取; 双频=两边带均值 (同原程序 DOTLRT_to_FY3G_MWRI_TB);
% Any failed sideband keeps the channel invalid.
if all(~isnan(tbv)) && numel(tbv)==numel(rtC.frs)
    tbch=mean(tbv);
else
    tbch=NaN;
end
rtC.h2=rtC.row_backend_identity;
row={t.key,rtC.ch,rtC.grp,t.fv,t.li,t.line,t.lat,t.lon,datestr(tline(t.li),'yyyy-mm-dd HH:MM:SS'), ...
    round((tline(t.li)-twrf)*1440,3),t.zen,t.raw,t.obs,t.qav,t.SatF,t.ok,t.reason, ...
    tbv(1),tbv(min(2,end)),tbch,t.obs-tbch,rtC.h2,rtry,fl};
end

function [p3in,sfc]=prep_px(grp,T_59,p_59,q_59,N_59,qr_59,br_59,qv_59,tskv,u10v,v10v,sssv,frs,f5,tab)
% prep_px  哨兵用单像元 p3in + 地表反射率行 (频率显式映射)
Rr=P3_PSD_reconstruct(q_59,N_59,qr_59,br_59,T_59,p_59,qv_59, ...
    zeros(59,1),zeros(59,1),zeros(59,1),zeros(59,1),tab,struct('check_numeric_integrals',false),NaN(59,1));
p3in=zeros(60,5); kk=find(Rr.ok);
p3in(kk+1,1)=Rr.mu(kk); p3in(kk+1,2)=Rr.lam(kk); p3in(kk+1,3)=Rr.n0_mass(kk).*Rr.rho_dry(kk);
p3in(kk+1,4)=Rr.Frime(kk); p3in(kk+1,5)=Rr.rho_rime(kk);
sfc=zeros(numel(frs),9,3); ang=0:10:80;
for jj=1:numel(frs)
    for ai=1:9
        [~,refl]=calcemis(frs(jj),ang(ai),0,1,[tskv f5],[u10v v10v],sssv);
        sfc(jj,ai,:)=[ang(ai) refl(1) refl(2)];
    end
end
end

function plot_channel_MPH(ch, TA, TB, sbmap, Long, Lat, chname, note, pngpath)
% plot_channel_MPH  原程序三面板风格 (pcolor lon/lat + coastlines); 仅本副本适配 MPH 输出
max_Long=max(Long(:)); min_Long=min(Long(:)); max_Lat=max(Lat(:)); min_Lat=min(Lat(:));
TAmin=min(TA(:)); TAmax=max(TA(:));
figure('Visible','off');
TitleName=sprintf('FY3G-MWRI--TA--%s',chname);
subplot(1,3,1),h=pcolor(double(Long),double(Lat),double(TA));axis equal; set(h,'edgecolor','none');title(TitleName);colorbar;colormap(jet);axis([min_Long,max_Long,min_Lat,max_Lat])
hold on;load coastlines;plot(coastlon,coastlat,'-k','LineWidth',1.5);grid on;ylabel('纬度(\circ)');xlabel('经度(\circ)');
subplot(1,3,2);
if ~all(isnan(TB(:)))
    TitleName=sprintf('FY3G-MWRI--DOTLRT--TB--%s',chname);
    h=pcolor(double(Long),double(Lat),double(TB));axis equal; set(h,'edgecolor','none');title(TitleName);colorbar;colormap(jet);clim([TAmin,TAmax]);axis([min_Long,max_Long,min_Lat,max_Lat]);
    hold on;load coastlines;plot(coastlon,coastlat,'-k','LineWidth',1.5);grid on;ylabel('纬度(\circ)');xlabel('经度(\circ)');
elseif ~isempty(sbmap) && ~all(isnan(sbmap(:)))
    TitleName=sprintf('FY3G-MWRI--DOTLRT--TB--%s (仅176.31边带, 通道不合成)',chname);
    h=pcolor(double(Long),double(Lat),double(sbmap(:,:,1)));axis equal; set(h,'edgecolor','none');title(TitleName);colorbar;colormap(jet);clim([TAmin,TAmax]);axis([min_Long,max_Long,min_Lat,max_Lat]);
    hold on;load coastlines;plot(coastlon,coastlat,'-k','LineWidth',1.5);grid on;ylabel('纬度(\circ)');xlabel('经度(\circ)');
else
    TitleName=sprintf('FY3G-MWRI--DOTLRT--TB--%s (无数据)',chname);
    h=pcolor(double(Long),double(Lat),nan(size(TA)));axis equal; set(h,'edgecolor','none');title(TitleName);axis([min_Long,max_Long,min_Lat,max_Lat]);
end
subplot(1,3,3)
if all(isnan(TB(:)))
    h=pcolor(double(Long),double(Lat),nan(size(TA)));axis equal; set(h,'edgecolor','none');
    title(sprintf('FY3G-MWRI--OMB--%s\n(未计算: %s)',chname,note));
    axis([min_Long,max_Long,min_Lat,max_Lat]);
else
    TitleName=sprintf('FY3G-MWRI--OMB--%s',chname);
    h=pcolor(double(Long),double(Lat),double(TA)-double(TB));axis equal; set(h,'edgecolor','none');title(TitleName);colorbar;colormap(jet);axis([min_Long,max_Long,min_Lat,max_Lat]);
    hold on;load coastlines;plot(coastlon,coastlat,'-k','LineWidth',1.5);grid on;ylabel('纬度(\circ)');xlabel('经度(\circ)');
end
if ~isempty(pngpath),saveas(gcf,pngpath);close(gcf);fprintf('  [图] %s\n',pngpath);end
end
