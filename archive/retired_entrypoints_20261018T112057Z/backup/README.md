# DOTLRT_P3ICE_Integrated

WRF（P3 微物理，mp_physics=50）→ DOTLRT 前向模型的单冰相迁移项目，整合版。
个例 = FY3G MWRI-RM 2024-01-13 18:44 granule（场景目录 `20240113_1844_1150to1250`）×
`wrfout_d01_3km_P3_2024-01-13_18:30:00`（观测与 WRF 时间差 +47~50 min，逐像元记录，不统称固定值）。

本目录由两个源项目整合而来（源目录保持只读，历史证据仍在其内）：
- `/home/heym/project/FY3G/DOTLRT_P3ICE` —— 单冰相迁移实验/诊断项目（本项目的代码与结果来源）
- `/home/heym/project/FY3G/DOTLRT_forward_model_P3ICE` —— P3-wrfout 接入原球形链的生产侧项目（复用其函数库：`DOTLRT_atmosphere_inputs`、`calcemis` 等，已收录于 `functions/vendor/`）

---

## 1. 项目目标与范围

- **要解决的问题**：把 DOTLRT 前向模型中的冰相从"WSM6 式冰/雪/霰类别拆分"迁移为**P3 单冰相参数化**（本机双矩 P3），并用 MWRI 亮温观测检验其微物理合理性。
- **P3**：Predicted Particle Properties（WRF 的 P3 微物理方案）——冰粒子由总量+数浓度（双矩）描述，凇附度 Fr 连续变化，质量-粒径关系 m(D) 分四段。
- **MPH**：本项目的实验模式名（multi-habit per level）——在 P3 PSD 之上，对 seg4 段按 v2 微物理匹配规则**逐层选择 ARTS habit**，经独立实验 mex（`mex_matlab_mrt_P3ICE_MPH`）计算；生产映射（L3 冻结规则）未被替换。
- **不是**重新实现 WRF 微物理：WRF 输出（q/N/qr/qg 等）只读使用，PSD 参数在 MATLAB 侧用 P3 双矩查找表重建。
- **实验输入**：现有 WRF 与观测，不要求新时次 WRF；补跑同步 WRF 不是继续推进的前提（作为已知混杂因素记录）。

## 2. 项目当前状态

- **26 通道接入已完成并通过有限样本数值验收**：`run_p3_scene` 默认进入新 `DOTLRT_FY3G_MWRI_Main_Ver8_batch_speed123.m` / `run_p3_scene_speed123`；原全通道入口保留；低于 89 GHz 使用原球形 MEX 十输入 HG 接口（phase_matrix=0），89 GHz 及以上使用 P3 MPH。低频 16 组全部 8 输出相对原程序逐位 0 K；高频 17 个频率、204 组 H/V 完成回归；三像元逐通道参考核对与重放通过，默认配置的共同有效像元 26 通道全部有效、重放新增 0 RT。记录 `results/all_channels_integration_20261017.json`。整场依旧暂停。

- **当前主程序**：直接打开 `DOTLRT_FY3G_MWRI_Main_Ver8_batch_speed123.m`，在顶部“用户配置”修改参数后点击运行。默认全 26 通道、fast8（初选 8 µm / 复查 2 µm）、12 workers、continue；低频为原球形 HG（phase_matrix=0），高频为 MPH、光学积分 4 µm、FAST_CACHE_V1。同输入 H/V 与有效习性相同方案复用亮温，Mie 表按原始频率与二进制身份持久保存。176.31/190.31 GHz 已批准查表（仅这两个频率 max=0.2 K / median=0.012 K），原冻结参考容差不改。历史 `run_p3_scene*` 仅作旧测试兼容，日常运行不需要配置结构体或其他启动脚本；整场暂停。
- **当前运行入口与进程上限**：日常直接运行 speed123 主脚本；推荐 12、上限 32 workers（2026-10-18 用户调整：12 仅为推荐默认，不再禁止增大）。主脚本自身调用资源设置，缺省值与会话池首选数为 12，空闲超时 1440 分钟；>32 的请求限制为 32。被暂停的历史对照任务为 CH23+CH9、492×100、500 像元/块、continue、统一卷积；历史逐位并行基准覆盖 4/8/12。原冻结脚本仅供历史复现，优化版使用独立内容标识，不直接沿用旧身份断点。
- **历史场景结果（2026-10-16）**：整场景规则降采样预览（920 RT+3 哨兵，2026-10-16）——文件在源项目
  `DOTLRT_P3ICE/results/`（`DOTLRT_TB_3km_MPH_20240113_1844_1150to1250_1150to1250.mat`、
  `MPH_20240113_1844_1150to1250_CH{9,23,26}.png`）与代码打包 `DOTLRT_P3ICE_Integrated_code.tar.gz`；
  本目录已有软球参考及本轮新增验证产物（见 §9）。全分辨率 89V 已启动并行化验证后**被用户叫停**（prep 完成、RT 未开始，临时缓存已清理）；这是历史运行状态，本轮整场对照的最新状态见下一项。
- **2026-10-17 修复进度**：第 1–4 项已修复并通过针对性检查；第 5 项真实 RT 重复中断、完整续跑、零 RT 重放及最终选择表一致性已通过（logs/real_scene_resume_20261017_v2.log）。第 6 项旧 LUT 失败（max 0.311 K），V2 通过 MPH 但未通过 S1 配置，V3 未验收中止，V4 边界、MPH 严格回归（max 0.0321612 K）与 CH9/CH23 三模式控制对照全部通过（max 0.0470427/0.0929208 K），已设为默认；第 7 项已启动独立长任务：MPH→S1→S3，各 CH23+CH9、492×100 网格、后续推荐 12、上限 32 workers、500 像元/块，原计划完成后自动执行 h 分布验证与 ΔTB 出图；现已按用户要求暂停并转入性能审计。
- **当前计算已按用户要求暂停（2026-10-17 09:02 北京时间）**：旧整场 runner/客户端组 9779、自动接续监控组 141171 均以 SIGSTOP 暂停，内存保留；实际监控 PID 为 logs/recovery_supervisor_job_20261017.json 中的 141171。暂停记录 logs/calculation_pause_20261017.json；CH23 最终预处理缓存已保存，CH9 的 dd/4 复查尚未落盘。后台不会自动继续，不得未经用户恢复指令发送 SIGCONT。后续推荐 12、上限 32 workers。旧运行与接续状态文件均记录 paused_by_user；目前已完成无损优化，用户已批准光学积分 4 µm，合并版本已验收并设为默认；选择器精度和习性阈值不变。整场仍暂停。恢复时按 logs/optimization_handoff_20261017.json 启动验收通过的新任务，不恢复会选择旧 V4 的监督进程。
- **本轮已验收代码快照**：`archive/validated_v4_code_20261016T185505Z.tar.gz`（含当前静态清单、代码、MEX、编译记录和通过报告；大气/WRF 等大输入按清单引用，不重复打包）。
- 哨兵基线（冻结 L3，逐位复现）：89V 中心 TB=127.855881836534（±0.05）、165.5V 中心两边带均值=154.899716818476（±0.01）。

- **2026-10-18 预处理无损提速已接入**：`all_channels` 与默认 `speed123` 主脚本改为一次性拼接习性结果；缓存选择器按原覆盖率门槛提前排除候选、复用固定体积及习性密度。223 组十输出和最终选择 ID 逐位一致；三像元 CH23 相对原预处理参考 max|ΔTB|=0 K、重放新增 0 RT。拼接微基准 7.737157→0.029948 秒，不代表整场提速倍数；PSD、积分网格、阈值与复查规则未改。证据 `results/prep_exact_optimization_tp6acd00aa_3be7_4337_bcc2_f446ef699a5f.json`，备份及状态 `logs/prep_opt_work_20261018.json`。代码身份变化后新建对应缓存，旧缓存不覆盖；未启动或恢复整场。当轮静态快照为 `manifest_prepopt_20261018.csv`，旧清单保留。


- **2026-10-18 快速选择试算档已接入并通过小样本检查**：两个全通道主脚本支持显式 `selection_profile='fast8'`（初选 8 µm、复查 2 µm），当时缺省为 `validated` 的 2/0.5 µm；光学积分维持 4 µm，覆盖率/匹配门槛、复查触发、并列与回退规则不变。4 根代表柱的选择＋复查三次热态中位耗时 1.117724→0.326543 秒（3.4229 倍，仅该阶段），最终习性 ID 未变；三像元全 26 通道共 76 个有效样本相对原档 max|ΔTB|=1.0624035e-10 K ≤ 用户试算目标 1 K，HG 逐位相同，快速档重放新增 0 RT，旧 `all_channels` 入口 CH23 与新入口差值 0 K。报告 `results/fast8_trial_tp3d6794ec_7313_4953_92fa_684939bf372b.json`。用户另批准将 speed123 脚本默认通道由 23:26 修正为 1:26；修正后不指定通道的单像元预览覆盖 26 通道、每通道有效 1 个、重放 0 RT（`results/fast8_default_tpf98ab080_fc76_45e3_b7c4_2afcc2fe56a9.json`）。完整数值对照采用显式 1:26 并保留修改默认值前的脚本快照；最终代码另做默认入口测试。缓存/断点身份纳入选择档位，快速档亮温缓存单列 `scratch/tb_cache_speed123_v1/fast8/`；旧产物保留。该样本不是整场误差上界，未验证整场 h，原 ref.tols 不变；未启动/恢复整场、未编译 MEX。交接 `logs/fast8_trial_handoff_20261018.json`，当轮静态清单 `manifest_fast8_20261018.csv`。

- **历史配置启动脚本已归档**：此前新增的 `start_p3_scene_fast8.m` 已按用户简化入口要求归档到 `archive/before_direct_main_20261018T110032Z/start_p3_scene_fast8.m`，日常直接运行 speed123 主脚本。原静态检查记录 `logs/launcher_handoff_20261018.json` 和当轮静态清单 `manifest_launcher_20261018.csv` 保留。

- **2026-10-18 日常入口已统一为直接运行主脚本**：顶部“用户配置”默认全 26 通道、fast8、12 workers、continue，主脚本自行设置资源上限和 1440 分钟空闲超时；无需外部 cfg 或启动函数。直接执行主脚本的单像元默认 26 通道、三像元 CH23 与已有快速版参考 max|ΔTB|=0 K，断点重放新增 0 RT；本轮实际串行验证，未启动整场。报告 `results/direct_main_entry_tp67714fae_e78e_4d35_bb35_e0768281bdc6.json`，交接 `logs/direct_main_handoff_20261018.json`。数值计算主体、MEX、LUT 与阈值未改；旧 `run_p3_scene*` 文件原样保留给历史测试兼容，不参与直接运行；多余启动脚本已归档。当前静态清单 `manifest_directmain_20261018.csv`。

## 3. 物理与计算原理（以当前已验证实现为准）

- **低频 HG 路径**：CH1–8、CH11–18（10–37、50–60 GHz）直接使用球形项目 `DOTLRT_FY3G_MWRI_Main_Ver8_batch.m` 的 `phase_matrix=0` 十输入 MEX 调用；同一 WRF P3 输入提供总冰/云水/雨水密度，雪/霰密度保持 P3 的 0，不调用 P3 粒径谱重建、软球查表或习性选择分支。以下 P3 PSD/习性描述适用于高频路径。
- **P3 PSD 重建**（`functions/P3_PSD_reconstruct.m`）：由 WRF 的 qice/qnice/qrim/qibrim+T/p/qv 经 P3 双矩查找表（`data/p3_psd_branch_audit.mat` 的 tab）得 μ、λ、n0（质量闭合口径：n0=q/M_int），逐层输出 p3in(60×5)=[mu lam n0_mass*rho_dry Frime rho_rime]（第 1 行为地表占位，层索引 = level+1）。
- **m(D) 四段**：D≤Dth 实心球 π/6·900·D³；Dth<D≤Dgr 未凇附 0.0121·D^1.9；Dgr<D≤Dcr 完全凇附 cgp·D³；D>Dcr 部分凇附 c4·D^d4（Dth/Dgr/Dcr 由 Fr/rho_rime 迭代求解，收敛 1%）。
- **四粒径段**：seg1（D≤Dth）与 seg3（完全凇附）为**等质量软球 Mie**（MG 混合介电，已验收 V4 Mie 表；表外/低温边界返回原在线 `bhmie`）。FAST_DD4_V1 光学积分 dd=4e-6，窗口 dlo=max(2e-6,dm/50)、dhi=min(0.08,dm·50)；原在线/V4/FAST_V1/V2 保留 dd=2e-6；选择器保持 2 µm，dd/4 复查 0.5 µm。seg2 沿用 **L3 冻结规则**（`data/habit_selection_map_L3.mat`）；seg4 在 MPH 模式按 **v2 微物理匹配**逐层选 ARTS habit。
- **v2 选择规则**（冻结，勿因结果调整）：候选 habit 须覆盖分数 ≥0.5；最小化 `M_rho_psd_s4a`（覆盖内 P3 质量与 habit 等质量体积密度的加权相对差，上限 0.5）；并列依次比 |r_s4a−1|、覆盖分数、库序号（TIE_REL=1e-6）；dd/4 加密复查翻转的层标为数值不稳定、回退 S3（seg4_id=0）。匹配不足（无候选达标）保留 S3 原 habit 并打标 mph_fb。
- **覆盖外回退**：habit LUT 的 Dmax 覆盖之外的档位，用等质量软球 Mie（m_habit:=m_P3）计算，逐像元逐层打标 fb_mfrac。已知现象：回退全部为大粒径端（dm>habit Dmax）；SmallBlock/EvansSnow 光学覆盖 0.46–0.61，LargeBlock/IconSnow/LargePlate ≈1.00（离线分析，软球主导层的离线 Mie 与 Fortran bhmie 在大 x 有实现差，光学覆盖率按**下限**标定，见源项目 `results/p3_mph_covcheck.csv`）。
- **质量重归一化**：每段 r_blend = seg_ip3cov/seg_ihabcov（整段混合，回退档质量按 P3 计），Ksca_post = r×Ksca_pre，g 不变；seg1/seg3 的 r=1（定义值）。ensemble 关闭、g 修正（gcorr）关闭（l3f=[1 0 0 1]）。
- **habit LUT**：原 `data/habit_lut_L4.mat` 保留，供质量匹配及原 89/CH23 光学。新 `data/habit_lut_allfreq_v1.mat` 从同一九种 SSD 生成 18 个频率节点（含原 165.5 中心，实际 RT 为 17 个频率），保留原 Dmax/Dveq、温度 190/230/270 K 与五个旧节点值；新增频率从原 SSD 线性插值，不做频率外推。每次 MEX 调用向旧接口提供当前频率的光学切片；不以 89 或 165.5 的光学量冒充 118 GHz。
- **RT 与通道**：mex 内 DOTLRT 求解器（8 流、9 地表角、60 行输入含地表）；每 RT 一次整柱求解，输出 o{1}=[H V]，按通道选择极化。地表为逐像元逐频逐角 calcemis（FASTEM-5 系数文件+FASTEM-6 mex）。通道合成：单频直取；双频=两边带均值（同原程序 `DOTLRT_to_FY3G_MWRI_TB`）；全 26 通道路由均完整合成，包括 CH26 的 176.31/190.31 GHz。极化按场景 HDF Description：CH1–18 为 V/H 成对，CH19–26 全部 V，纠正原辅助映射把 CH19/24–26 取 H 的问题。原观测缺测/QC 无效像元仍保留 NaN，不强行补值。

## 4. 运行流程与命令

日常只使用 `DOTLRT_FY3G_MWRI_Main_Ver8_batch_speed123.m`。在 MATLAB 编辑器中打开该文件，在顶部“用户配置”修改通道、进程数、模式等参数，然后点击“运行”。默认已开启当前采用的提速选项：fast8、H/V 共用与亮温复用、磁盘 Mie 表缓存；预设 26 通道、12 workers、continue。配置直接写在主脚本中，无需另外构造 `cfg` 或调用启动封装。

```matlab
% 可在编辑器直接点击“运行”，也可执行：
run('/home/heym/project/FY3G/DOTLRT_P3ICE_Integrated/DOTLRT_FY3G_MWRI_Main_Ver8_batch_speed123.m');
% 默认运行整场；agent 未经用户明确恢复指令不得执行整场计算。
```

- 启动顺序：通道请求校验 → 场景定标/几何哨兵 → 输入/代码/MEX 内容 hash、S2 缓存来源核对 → 按本 run 独立 scratch 与进程池 → 低频 HG 密度准备 / 高频 PSD 与选择预处理（分别缓存）→ 高频 dd/4 后最终选择表冻结 → L3 哨兵 → 分块 RT/不可变断点 → 逐通道统一卷积、有效掩码、图片和辅助统计 → 唯一文件名保存。成功结束只清理本 run scratch，保留断点。当前仅接受冻结单场景，不能拿同一个 S2 缓存冒充其他场景。

- **配置头**（脚本顶部，同原球形主程序风格）：
  - `single_scene`/`run_mode`/`dataset`：场景选择；`MWRI_frequency_channel`：要计算的通道，默认 `1:26`；低频 CH1–8/11–18 为原球形 HG，高频 CH9–10/19–26 为 P3 模式。`run_p3_scene_fast` 保留旧的 `[9 23 26]` 路由和部分 CH26 诊断，仅用于旧版本复现。
  - `flag_downsample`：1=规则降采样预览（预算 `MAX_RT_PER_GROUP`/通道组）；0=全分辨率 492×100。
  - `selection_profile`：当前主程序默认 `'fast8'`，使用 8 µm 初选、2 µm 复查；在顶部改为 `'validated'` 可使用 2 µm 初选、0.5 µm 复查。复查触发条件、覆盖率/匹配门槛、并列与回退规则不变，光学积分仍为 4 µm。1 K 是此前相对原档的样本筛选目标，不是整场误差上界，也不替代冻结参考容差。
  - `flag_parallel`/`num_workers`：进程池并行开关与 worker 数；主程序推荐 12、上限 32（>32 由 p3_resource_policy 截断；基准 4/8/12 与串行逐位一致）。
  - `mode`：'continue'=按完整内容标识复用最新独立 attempt，仅补缺失/失败行；'overwrite'=建立新 attempt 重算，保留旧块。每块保存内容校验值。
  - `flag_save_diag`：目前仅支持 0；Fortran 临时 diag 写入各 run/worker 独立目录，优化版 worker 默认使用 /dev/shm，结束后清理，失败时可回退项目 scratch。1 的逐像元归档未实现，明确报错，不再声称保留该功能。
  - `flag_beam_convolve`：仅全分辨率有意义（降采样网格有 NaN 空洞不适用）；`flag_imaging`/`flag_save` 同原程序。
- `keep_worker_pool`：优化版默认 false；整场三方案驱动设为 true，模式间保留已建 Mie 表的工作进程。只复用相同输入/代码/MEX 身份和进程数的本项目进程池，整场驱动退出时关闭。`native_diag_memory` 默认 true，仅把小型临时诊断写到内存盘，不迁移 Mie 大表。
- **输出（工程修复版）**：`results/DOTLRT_TB_FULL_CH<通道列表>_<场景>_<模式>_<唯一runID>_<内容hash>.mat`；子集/降采样为 `DOTLRT_TB_PREVIEW_...mat`，不覆盖旧文件。保存最终 `TbMap/valid_mask`、原始 `TbMap_raw/valid_mask_raw`、边带图、beam_meta、辅助 Bias_OMB/RMSE_OMB 与完整输入标识。图按唯一 runID 和物理模式命名，采用同一最终亮温场。冻结文件按唯一 runID 命名，选择表来自 dd/4 后的最终缓存。

- **绘图**：主程序内嵌 `plot_channel_MPH`（复刻原程序三面板风格）；重绘只需重新运行对应通道（结果已存 TbMap）。
- **整场三方案对照入口**：恢复整场后运行 `python3 tests/run_validation_study.py mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1 --workers 12`。先经 `tests/run_full_validation.m` 各后端回归/批准检查（标签 `speed123_h_validation_v1`，旧入口仍可复现，不把 4 µm 冒充为相对 2 µm 的逐位等价），再按 MPH→S1→S3 运行 CH23+CH9，成功后自动 `analysis/compare_tb_h.py` 出 h、原始/卷积场差异与汇总 JSON；失败立即终止，不把不完整结果写成完成。

- **环境**：MATLAB R2022b（`/home/public/MATLAB/R2022b`）、Parallel Computing Toolbox（进程池）、Mapping Toolbox（`load coastlines`）、gfortran（mex 编译用，已编译 mex 直接可用）。

## 5. 代码说明（目录树）

```
DOTLRT_P3ICE_Integrated/
├── README.md, manifest.csv（历史）、manifest_v2.csv（前轮静态清单）、manifest_prepopt_20261018.csv（前轮快照）、manifest_fast8_20261018.csv（前轮快照）、manifest_launcher_20261018.csv（前轮快照）、manifest_directmain_20261018.csv（当前静态快照，不含自身）
├── DOTLRT_FY3G_MWRI_Main_Ver8_batch_speed123.m  日常唯一主入口，顶部配置后直接运行
├── p3_resource_policy.m                     主脚本自动使用的资源设置（推荐 12、上限 32）
├── run_p3_scene*.m                          保留给旧测试兼容，日常无需调用
├── DOTLRT_FY3G_MWRI_Main_Ver8_batch_MPH.m   原冻结计算脚本，仅由 run_p3_scene_frozen 调用
├── functions/                               本项目自有 MATLAB 模块
│   ├── p3_wrf_to_pixels.m                   WRF→像元大气剖面（P/PB/PH/PHB/qvars 走 netCDF；T/RH 走 NCL txt 缓存 data/wrf_txt/）
│   ├── P3_PSD_reconstruct.m                 P3 双矩 PSD 重建（μ/λ/n0，输入 tab 见 data/）
│   ├── p3_seg4_select_col.m / _layer.m      v2 逐层 seg4 habit 选择（冻结阈值/并列/回退；0 行守卫）
│   ├── p3_selection_policy.m                validated/fast8 选择网格及试算标签（物理门槛不变）
│   ├── p3_mph_worker_init.m                 parpool worker 初始化（独立 cwd 隔离 diag 写入）
│   ├── p3_channel_routes.m / p3_finalize_channel.m  通道白名单、统一卷积/掩码/辅助统计
│   └── p3_hash_value.m / p3_file_md5.m / p3_save_atomic.m / p3_checkpoint.m / p3_finalize_selection.m  内容标识、原子保存、不可变断点与最终选择表
├── functions/vendor/                        生产侧原样收录（不改动）：DOTLRT_atmosphere_inputs.m、WRFdata_quality_control.m、calcemis.m、fastem_6.m、DOTLRT_MWRI_beam_convolve.m、DOTLRT_to_FY3G_MWRI_TB.m、FY3G_MWRI_to_DOTLRT_channel_index.m
├── src/                                     MPH/L3 mex 的 Fortran 源码（网关 mex_matlab_mrt.F、bhmie.f、hydrometeor_P3_psd.f90（软球段改 softmie_lookup）、mrt.f90、softmie_lut.f90 等）
├── mex/                                     mex_matlab_mrt_P3ICE_MPH.mexa64、mex_matlab_mrt_P3ICE_L3.mexa64、mex_matlab_fastem6.mexa64
├── data/                                    运行必需数据
│   ├── habit_lut_L4.mat / habit_lut_p2.mat / habit_selection_map_L3.mat(.txt)
│   ├── obschain_cache_v1.mat(.md5) / p3_psd_branch_audit.mat / p3_seg4_freeze_v2.mat(.md5)
│   ├── fastem_5.mat / level2_build_cmds.txt / level4_baseline.md5 / region_baseline_v1.manifest
│   ├── abcd_inputs.mat                      S2 组大气（229M）
│   └── wrf_txt/modelTemperature|modelRHumidity_*.txt  T/RH 缓存输入（376M）
├── results/                                 最新有效结果与图（预览 .mat/PNG、区域基线 CSV/MAT/图、冻结记录；见 §9）
├── tests/
│   ├── run_baseline_check.m                 整合自检：hash 断言 + 165.5V 中心 L3 基线复现 + MPH 全回退逐位（2+2 RT）
│   ├── p3_mph_unittest.m                    MPH mex 接口 A–E 逐位单元测试（5 RT）
│   └── p3_mph_bench.m                       串行/4/8/12 worker 短基准（60 柱）
├── logs/、scratch/                          运行/编译记录（成功 run 清理自己的 scratch，编译快照保留）
```

历史开发脚本与中间产物（观测链/筛选/归因/level4/accept 等）**未纳入**整合版，需要时去源项目 `DOTLRT_P3ICE/diagnostics|archive` 查。

## 6. 接口与版本（当前实际使用，勿混用旧阶段 hash）

| 对象 | 文件 | md5 |
|---|---|---|
| 旧 MPH LUT mex（严格回归失败，主程序拒绝使用） | mex/mex_matlab_mrt_P3ICE_MPH_LUT.mexa64 | 68ab023e6ce0b72de88f221e59d332cc |
| MPH 在线参考 mex（独立参考，保留） | mex/mex_matlab_mrt_P3ICE_MPH.mexa64 | f4800b243020d82d62de8a5ed6f9892b |
| V4 加速 mex（保留的 2 µm 参考，严格验收通过） | mex/mex_matlab_mrt_P3ICE_MPH_LUT_V4.mexa64 | d97bdacb5682584265a0c7202167f5e2 |
| FAST_DD4_V1（保留的 4 µm 参考，用户批准） | mex/mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1.mexa64 | 050ac71048c1477e953128ede6602388 |
| FAST_CACHE_V1（当前默认，4 µm，精确磁盘表缓存） | mex/mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1.mexa64 | 6c9ad939084539bb20d25235f5cf5b79 |
| 低频球形 HG（原项目二进制副本） | mex/mex_matlab_mrt_spherical_HG_reference.mexa64 | 1fad96182e2002a336165dc61a80f835 |
| 高频精确在线 4 µm（新增频率回退/参考） | mex/mex_matlab_mrt_P3ICE_MPH_DD4_ONLINE_V1.mexa64 | 19877d82db6c3899f631fd324b5eb52e |
| 高频扩展光学表 | data/habit_lut_allfreq_v1.mat | 55923606eaaec850926ec1beb6876373 |
| L3 生产 mex（哨兵用） | mex/mex_matlab_mrt_P3ICE_L3.mexa64 | 51d8ab51513c7235228b602b93445be0 |
| FASTEM-6 mex | mex/mex_matlab_fastem6.mexa64 | 815cc5e04b1dba331889e037c1a61c9f |
| habit LUT（9 habit，MPH 用） | data/habit_lut_L4.mat | fd774eeada333714ac32a8bdc137c43a |
| habit LUT（L3 哨兵用） | data/habit_lut_p2.mat | 70d0236805d6a83d94fd881a9f6c93a3 |
| seg4 筛选冻结 v2（规则/hash 引用） | data/p3_seg4_freeze_v2.mat | 60116476458e773b7b0faab123417a3f |

- mex 调用（MPH，18 输入）：`mex_matlab_mrt_P3ICE_MPH(orbit, zen, 1, [freq 0 0 200 0.05], nstr=8, nsang=9, surf(9×3), nz=60, atm(60×9), scf=0, 1, p3in(60×5), 1, LUT9(40×47×9), GC9, [1 0 0 1], sel_map(4×11), seg4_id(60×1))`；输出 o{1}=[H V]（V 取 o{1}(2)），o{2}=τ，o{3}=分层 TB。l3f=[sel gf ens mph]；mph 模式要求 habit_flag=1、sel=1、ens=0；频率验证 [89,190.31]。
- 参数维度/单位：p3in 列 = μ[–], λ[m⁻¹], n0·ρ_dry[m⁻⁴], Frime[–], rho_rime[kg m⁻³]；大气 atm 60×9 与 L3 同布局；surf 行=[入射角°, Rv, Rh]。
- 构建（如需重编译，勿覆盖现有 mex）：`cd src && mex -compatibleArrayDims -output ../mex/<新名> mex_matlab_mrt.F variables.f90 Mie_phase.f90 mrt.f90 ... bhmie.f`（完整文件清单同 data/level2_build_cmds.txt 的记录格式；编译器=gfortran，R2022b）。旧 MEX 的精确构建命令未单独存档。新修复候选使用 `tests/build_p3_mex.m`，在独立 scratch 编译、拒绝覆盖旧二进制，编译参数和全部源文件 hash 存入 logs/<mex名>_build.mat，数值回归通过后才可切换。

## 7. 已完成内容（仅当前有效结论）

- **工程修复检查（2026-10-17；logs/engineering_final_20261017.log）**：末批次拼接、通道白名单、缺测足迹归一化/最终场统计、内容标识/不可变断点/损坏校验、dd/4 后冻结表已修复；6 像元真实 RT 两次中断后补齐、完整重放新增 0 RT 且 TB 逐位一致；89V 预检复现 127.855882 K；批量 nearest 回退与原逐点等价；μ=0 守卫修复（tests/test_selector_zero_mu.m 通过）；绘图导出及 h 空间重排/HDF 检查通过。
- **断线恢复资源检查（2026-10-17）**：当时的 12-worker 限制及 session-local 自动池/超时检查通过（logs/resource_policy_12_20261017.log）；整场/恢复文件锁阻止重复启动；2026-10-18 起 worker 策略改为推荐 12、上限 32（守卫测试已按新上限通过）；77 个主脚本/函数/Fortran/MEX 逐个 MD5 与已验收快照一致（logs/recovery_physics_audit_20261017.json）；仅调整根目录封装、资源策略及调度，不改物理规则、参考资产或旧缓存身份。
- **PSD 生产路径加速（2026-10-17）**：新增 check_numeric_integrals（默认 true），生产仅关闭重复三网格收敛诊断；20 代表柱非诊断输出逐位一致，中位 0.220825→0.002012 s（logs/psd_fast_path_20261017.log）；不降低 RT 粒径积分精度、不改习性规则。
- **S1 依赖补齐（2026-10-17）**：原样收录 `WRFdata_quality_control.m` 至 `functions/vendor/`（未改算法）；基线自检、S1 形状打包、原 L3 中心基线 154.899716818 K 及 MPH 全回退逐位检查通过（logs/s1_dependency_check_20261017_v1.log）；未运行完整 WRF→S1→RT 链，不构成模拟精度验证。
- L1（P3 PSD+软球）/L2（固定分段 habit）/L3（外置 habit 选择）三级 mex 接入与逐位回归完成；生产映射 v1.0 冻结；L4/MPH 实验 mex（逐层 seg4 habit、9 槽 LUT、默认关闭）单元验证 A–E 逐位通过。
- 筛选积分对齐生产等效网格（质量闭合 1:1）；冻结 v2（hash 见 §6）。
- 最小区域 MPH 实验（210 柱，315 RT+3 哨兵，0 失败）：观测冷区（26 柱掩码）O-B 89V S3 +62.3→MPH +33.0、165.5V +79.5→+63.1；corr(obs,sim) 不变（幅度分布改变、空间共位未改变）。覆盖适用性：habit 光学占 seg4 中位 0.999、质量 0.994，回退为大粒径端；离线 Mie 大 x 差已按**下限**标定。
- 整场景预览（规则降采样 920 RT+3 哨兵）：89V Bias −1.58/RMSE 10.96、165.5V −2.98/22.59、183±7 通道不合成（见 §8）。图与 .mat 见 results/。
- 性能：进程并行化（12 workers 基准，串行/4/8/12 逐位一致）；全分辨率 89V 的并行化验证已通过短基准（60 柱：串行 152.6 s、4w 43.9、8w 29.5、12w 22.3）；本轮整场景进度见 §2。
- **软球 Mie LUT 化历史记录（已被当前实测纠正，不能作为当前验收证据）**：seg1/seg3/覆盖外回退的在线 bhmie 换成 (x,fv,T) 预计算表+三线性插值（`src/softmie_lut.f90`，混合网格：小 x 对数/大 x 线性）。回归（20 柱×4 频，`tests/regress_softmie_lut.m`）：median|ΔTB|=0.0000 K、max|ΔTB|≈0.12 K（仅强冰柱高频道；容差 0.15 K 已验收）；seg2 habit 段逐位不变；强冰柱 RT 9–15 s → ~1–2 s。软球段误差本质是 Mie 效率大 x 波纹的插值下限（qsca 逐档 p99≈17%、g 绝对 p99≈0.36），非网格/实现缺陷——据此把验收容差定为 0.15 K；参考 mex f4800b24 保留。
- **2026-10-17 当前版本重新回归**：旧加速 MEX `68ab023e...` 未通过 ref.tols（max 0.311 K），原”约 0.12 K/已验收”作废；纯 habit 覆盖行与回退行必须分开检查。V2（md5 `d8a4f165...`）MPH 回归通过（max 0.03238 K）但 S1 控制配置失败（0.13853 K）；V3 未验收中止。V4（md5 `d97bdacb...`）边界、MPH 严格回归（max 0.0321612 K）及 CH9/CH23 三模式控制对照（max 0.0470427/0.0929208 K）全部通过，设为默认；主程序仅接受已验收 V4 或原在线参考并核对二进制 hash。旧二进制/候选均保留，勿因名称相似误用。报告：results/softmie_regress_*_V4*.mat、results/control_backend_regress_*.mat。误差上限为代表样本回归结论，不宣称所有整场像元的插值误差均已验证。
- 重大旧错误（只记更正与影响，不复发排错史）：观测冷区掩码曾误用补集（79 柱），冻结口径为 obs≤p25=26 柱；"覆盖外回退占 τ 0.77"为层计数口径误报，已撤回并给出直接光学分离数字；旧 WDM6 链的"S1 观测未切片/S1 几何配 S2 大气"等问题仅在本副本修复、原项目保持原样。

## 8. 未完成与限制

- **后续精度验证口径（2026-10-17 用户明确）**：考虑模拟与观测的空间错位及其双重惩罚效应，以参考论文 §IV-C 式 (17) 的亮温直方图拟合参数 **h** 为主要分布评价指标，不单凭逐像元 O-B、RMSE 或相关系数判定方案优劣。本轮实现固定 0–400 K、1 K 分箱、log10，空箱计数替换为 0.1，分母为替换前观测非空箱数，分子包含模拟独有的箱。Kim 2024 式 (17) 的 1 K 箱宽与 [Geer & Baordo 2014 §4.2/式 (8)](https://amt.copernicus.org/articles/7/1839/2014/) 的非空观测箱归一化及图 5 的 log10 已核对；实现及空间重排/HDF/共同掩码检查在 analysis/compare_tb_h.py 与 tests/test_histfit_h.py、test_comparison_io.py。
- **方案间一致性检查**：在相同大气输入、观测几何、频率及足迹处理下，对比 MPH 与 P3 软球（S1）、冻结规则非球形配置（S3）的模拟亮温差 ΔTB；如使用 O-B 差异，则在共同有效像元上比较，满足 Δ(O-B) = −ΔTB。结果相近可支持当前方案合理、无明显大异常，但不能单独证明其模拟精度更高；与观测的分布拟合优劣由 h 及分布图评估。
- **频率覆盖与近似**：新默认入口已补齐 26 通道及高频两侧边带；CH23 为保持已批准结果，冰光学仍取原 165.5 GHz 中心值（气体与地表按实际两边带计算）。其余新增高频使用实际频率的 SSD 切片。176.31/190.31 GHz 原因中位误差 0.0113934/0.0117091 K 超过 0.01 K 而回退在线；现按用户批准改用查表，仅这两个频率采用 max=0.2 K / median=0.012 K；旧参考容差及旧入口不改。
- **无实测 SRF**：无传感器光谱响应卷积；无带宽积分（原程序同样为近似）。
- **足迹/波束卷积**：全分辨率可选 `DOTLRT_MWRI_beam_convolve`，降采样网格不适用；历史降采样预览未卷积；本轮完整对照统一开启卷积，同时保留原始场。
- **时间/位置差异**：文件名 18:44 为观测轨道文件起始时刻；实际切片约 19:16–19:19 UTC，WRF 为 18:30 UTC（差约 47–50 min），是未排除的混杂因素；不把平均 O-B 减小当作"物理更正确"的单独证据。
- **软球介电来源核实（2026-10-17）**：实际调用 `hydro_master_derivatives.f90:h2o_ice_diel_d`，该实现为 Warren 表及 Hill 插值，声明温度范围 193.15–273.15 K；不是部分旧注释所称的 Mätzler 模型。ARTS 数据的介电来源与其不同，这是后续物理评价需区分的限制。本轮不改变原介电模型。
- **Jacobian**：mex 有 dTb 输出槽（o{4:7}），但 MPH 路径未验证，不视为可用。
- **候选数据库**：9 habit 覆盖有限（SmallBlock/EvansSnow 光学覆盖 0.46–0.61），回退为大粒径端；离线软球 Mie 与 Fortran bhmie 在大 x 有实现差（覆盖下限标注）。
- **并行与性能现状**：历史 4/8/12 worker 逐位检查及本轮 4 worker 真实续跑通过；旧 LUT”约 0.12 K 已验收”已由本轮严格回归纠正（§7）。每 RT 仍写临时 diag，未将 I/O 优化冒充已完成；PSD 生产路径只省已验证等价的重复诊断。
- 全分辨率 89V/CH23 的最新状态见 §2；用户已授权按队列依次修复、测试并推进整场对照，不再等待重复启动确认。多独立个例的精度结论仍需额外数据。

## 9. 最新有效结果

本目录 `results/` 保留软球回归参考及 2026-10-17 新增的冻结/测试产物；本轮完整场景与分布验证的实时状态、日志和结果索引以 §2 及 validation_study_status_*.json 为准。历史有效场景结果仍在以下两处（不覆盖）：

- **源项目**：`/home/heym/project/FY3G/DOTLRT_P3ICE/results/`（只读保留，44 个文件）——
  - 整场景预览（2026-10-16，规则降采样 920 RT+3 哨兵，全幅均匀抽稀）：`DOTLRT_TB_3km_MPH_20240113_1844_1150to1250_1150to1250.mat` + `MPH_20240113_1844_1150to1250_CH{9,23,26}.png`。有效像元掩码 valid_mask 在 .mat 内；89V Bias −1.58/RMSE 10.96、165.5V −2.98/22.59（全幅网格含晴空海面，勿与雪带区域 O-B 直接比较）；ch26 无通道合成值。
  - 区域基线/对照（最小区域 210 柱，冻结口径）：`p3_region_run.csv`（S3 基线）、`p3_region_cfg.csv/.mat+图`（S0/S1/S2/S3/F 对照）、`p3_region_stats_corrected.csv`（更正后冷区统计）、`p3_mph_region_run.csv` 等 MPH 区域包结果、`p3_mph_covcheck.csv`（光学/质量覆盖分离）。
  - 冻结记录：`p3_main_mph_freeze.mat+.md5`（预览 run）、`p3_mph_region_freeze.mat+.md5`（区域选择）；v2 规则在 `data/p3_seg4_freeze_v2.mat+.md5`。
- **代码打包快照**：`/home/heym/project/FY3G/DOTLRT_P3ICE_Integrated_code.tar.gz`（打包于精简前，内含上述 results/ 全部文件与当时版本的 README）。
- 未解决的统计冲突：无未决冲突；注意"暖区数字"曾与"冷区数字"口径混淆（已更正，见 §7）。

## 10. 修复队列与已实施优化（完整证据在 logs/ 与 results/ 报告 JSON）

- 队列第 1–6 项已修复并验收（S1 依赖、末批次拼接、通道路由、卷积与输出一致性、断点/缓存/冻结记录、软球 LUT 回归）：逐项记录与日志见 §7；V4 全部配置对照通过并设为默认，参考资产与旧清单保留。
- 第 7 项（全分辨率三方案对照与 h 分布验证，长任务）状态见 §2。恢复后运行 `python3 tests/run_validation_study.py mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1 --workers 12`：先经 tests/run_full_validation.m 各后端回归与批准检查，再按 MPH→S1→S3 运行 CH23+CH9，成功后自动 analysis/compare_tb_h.py；失败立即终止，不把不完整结果写成完成。历史估计 12 workers 约 4–6 小时，不以逐像元 O-B 单独判断精度优劣。

**性能审计（2026-10-17，用户要求暂停计算后）**：证据 `results/speed_audit_20261017T011902Z/summary.json`、`logs/speed_audit_20261017_v3.log`、`logs/selector_tradeoff_20261017.log`。光学路径占总耗时中位 99.744%（P3 冰 99.497%，RT 求解 0.204%）；H 分支 49.847%（当前只取 V）。审计时的候选方案表（复查并行/质量曲线缓存、V 只算 V、ARTS 索引预计算、三方案复用、诊断开关/Mie 表复用、自适应积分、复查频次、CH23 中心频率近似）已获授权实施，实际状态见下；未实施项需先量化 ΔTB（中位/p95/p99/max）与 h 变化由用户决定；暂不降 RT 流数或删 Jacobian。原冻结参考及 0.10/0.01 K 验收记录不变。


**无损阶段实施（2026-10-17，全部逐位回归通过）**：公共入口 `run_p3_scene` 切换至优化主脚本与 FAST_V2，原主脚本/`run_p3_scene_frozen` 保留，77 个冻结文件逐字节未改（备份 `logs/optimization_work_current.json`）。选择器固定质量曲线缓存 + dd/4 并行：CH23 全部 253,794 条候选及全部 seg4 ID 逐位相同，复查仍为原 255 层回退（报告 `results/selector_cached_fullscene_*.mat(.json)`）。H/V 共用单频层光学量：54 组 H/V 及全部 8 输出相对 V4 逐位 0 K，中位加速 V1=1.809/V2=1.928 倍（报告 `results/native_shared_*_FAST_V{1,2}.mat(.json)`）。三模式保留工作进程/Mie 内存表：复用池与新建池逐位一致（`results/worker_pool_reuse_*.mat(.json)`）。小型诊断走独立 /dev/shm，回退 scratch，输出逐位一致（`results/native_scratch_*.mat(.json)`）。主程序集成：真实 3 像元重放新增 0 RT 逐位一致，公开入口守卫全部通过（`logs/fast_scene_integration_final_20261017.log`、`logs/fast_public_guards_20261017.log`）。原整场及监督进程仍 SIGSTOP 暂停，恢复交接见 `logs/optimization_handoff_20261017.json`。

**4 µm 决策前试验（历史记录，保留当时”未采用”状态）**：选择器 2 µm、复查 0.5 µm 与物理阈值不变。6 个 CH23 网格代表柱的 V 极化通道合成亮温最大变化：S1 89V 0.00004826 / CH23 0.00026409 K；S3 0.03592480 / 0.11941566；MPH 0.01449818 / 0.03332816（完整 median/p95/p99/max 与最差像元见 `results/optical_dd4_impact_20261017.mat(.json)`）。此为代表柱模拟差，不是整场/卷积场误差保证，未计算整场 h 变化。生成报告时尚未批准，默认仍为 2 µm；原实验二进制 `mex_matlab_mrt_P3ICE_MPH_DD4_EXPERIMENT` 被生产入口拒绝。汇总与图见 `results/optimization_20261017/summary.json`、`speed_and_tb_impact.png`。

**4 µm 合并版本（历史批准，FAST_DD4_V1 为当时默认）**：决定记录 `logs/dd4_user_approval_20261017.json`；光学积分 4 µm，选择器 2 µm、复查 0.5 µm 与物理阈值不变。新模块 `src/hydrometeor_P3_psd_gridcache_dd4.f90` 仅改两处光学 dd=4e-6（dmin 仍 2e-6），新二进制 FAST_DD4_V1 md5 `050ac71048c1477e953128ede6602388`，77 个冻结文件与 CH23 旧 prep MD5 未变（`logs/approved_dd4_preflight_20261017.json`）。合并验收：54 组两极化与 4 µm 试验逐位一致，新增 max|ΔTB|=0 K（对比对象是 4 µm 试验，不解释为相对 2 µm V4 零误差；报告 `results/approved_dd4_*.mat(.json)`）；真实 CH23 三像元重放新增 0 RT、输出逐位一致；后端批准检查、旧实验 MEX 拒绝、32→12 限制均通过（`logs/approved_dd4_adoption_20261017.log`）。整场依旧暂停，代表柱结果不构成整场误差上界，未产生新的全场 h 结论；观测验证仍以 h 分布为主。

**26 通道混合接入（2026-10-17，已完成工程与有限样本验收）**：新增 `run_p3_scene_all`、`DOTLRT_FY3G_MWRI_Main_Ver8_batch_all_channels.m`、`p3_all_channel_routes`、`p3_low_hg_rt`、`p3_lut_at_frequency` 与 `p3_finalize_all_channel`，原函数与冻结主程序不修改。低频用原球形 phase_matrix=0 的十输入调用；高频保留批准的 4 µm、选择 2 µm、复查 0.5 µm。低频 8 频率×2 柱，H/V 和全部 8 输出相对原 MEX 逐位一致，ΔTB=0 K；所有高频 17 频率×4 柱×3 模式共 204 组 H/V 完成比较。新增频率仅在原 max=0.10 K / median=0.01 K 内采用查表，否则使用在线 4 µm；176.31/190.31 GHz 因中位数超限走在线，原 89/CH23 已批准配置保持不变。报告 `results/all_channel_contracts_v1.mat.json`、`results/all_high_frequency_regression_v1.mat.json`。

实际三像元全 26 通道经独立逐通道 HG/在线 MPH 核对，max|ΔTB|=0 K；CH1/2 因边缘像元原始观测缺测各有 2 个有效样本，其余通道各 3 个，失败/重试为 0；完整重放新增 0 RT。默认加速配置另用共同有效 FOV167/line34，26 通道各 1 个有效样本、重放 0 RT。默认预览只验收输出/重放，不把未做的默认配置直算差值写成已测 0 K；其范围说明见 `results/all_channel_scene_default_scope_v1.json`，三像元直算报告为 `results/all_channel_scene_reference_v1.mat.json`。26 通道足迹常量场检查通过，旧 CH9/23/26 足迹处理逐位不变；h 数据读取已支持所有 S1/S2 通道，`tests/test_comparison_io.py` 通过，h 定义不变。汇总 `results/all_channels_integration_20261017.json`；测试最多 6 workers，运行上限仍为 32，未启动或恢复全场，没有新的全场 h 或物理优越性结论。现有三方案整场验证驱动仍显式选 CH23+CH9，不冒称已经完成 26 通道整场验证。

**speed123 三项优化（用户批准，已验证并设为默认）**：新主程序/内核保持旧版本；H/V 与跨方案只复用完整物理输入相同的 H/V 亮温，不复用 Jacobian 或诊断。Mie 表以二进制 MD5 和原始频率位模式隔离，使用进程锁、完整性校验与原子发布；文件在 `scratch/softmie_tables_v1/`，每频率约 490 MB；亮温缓存分片存于 `scratch/tb_cache_speed123_v1/`。`use_tb_cache=false` 可关闭亮温复用以作同输入核对；`mode=overwrite` 重建断点时仍可命中物理缓存。60 组 H/V 的全部 8 输出及额外 14 频率 H/V 相对旧内核逐位一致；三方案缓存开关逐位一致（MPH 为 26 通道；S1/S3 各为 CH1/2/9/10/26 五通道）。三像元全通道 RT 调用 100→74，复用 26 次，重放 0 RT；相对已有在线 4 µm 三像元参考最大亮温差 0.032750735 K。本次三像元、3 worker 的 RT 阶段观测耗时 116.1→111.0 秒；首次载入及小样本开销会影响计时，不能把调用次数降幅当作整场耗时降幅。这些是有限样本数值/工程检查，不构成整场误差上界或全场 h 结论。176.31/190.31 GHz 原查表样本最大误差 0.0684734/0.0701791 K；放宽范围见 §2/§8。整场驱动已支持新内核、使用独立 speed123 状态文件；仍仅选 CH23+CH9，未经恢复指令不运行。证据 `results/speed123_adoption_v1.json`；上限 32 workers，旧整场/监督组保持暂停。

## 11. AI 接手约束（新对话必读）

协作读取/输出/验证规则见工作区根目录 `../AGENTS.md`（本 README 中的文件引用是索引，不是待读清单）。

1. 先读本 README 与 `tests/run_baseline_check.m`，运行自检确认环境后再动手。
2. 不修改源项目（`DOTLRT_P3ICE`、`DOTLRT_forward_model_P3ICE`、原球形项目）、WRF 与共享 SSD 数据。
3. 不覆盖基线产物与冻结文件（mex/LUT/映射/结果/断点）；新结果用新文件名或记录版本。
4. 不按 O-B 自动调 habit、阈值、权重；选择规则/物理/数值精度改动必须先逐位回归（tests/ 现有检查+目标断言），不得事后放宽容差。
5. 不把计划写成已完成；正在运行/未完成状态如实记录于 §2。
6. 普通任务更新本 README 相应章节，不再每轮新建 MD。
7. 输出以可运行代码与实际图片为主；项目无 LICENSE 文件——源码系内部 DOTLRT 衍生（含 ARTS habit LUT 数据），对外分发/授权状态未明，打包分发前需另行确认。
