# DOTLRT_P3ICE_Pro
> 本目录为 `DOTLRT_P3ICE_Plus` 的独立拷贝（DOTLRT_P3ICE_Pro），是当前指定的后续优化目标；与 `../DOTLRT_P3ICE`、`../DOTLRT_P3ICE_Plus` 完全独立。

WRF（P3 微物理，mp_physics=50）→ DOTLRT 前向模型的单冰相迁移项目，整合版。
个例 = FY3G MWRI-RM 2024-01-13 18:44 granule（场景目录 `20240113_1844_1150to1250`）×
`wrfout_d01_3km_P3_2024-01-13_18:30:00`（观测与 WRF 时间差 +47~50 min，逐像元记录，不统称固定值）。

当前运行依赖均使用本 Pro 内的副本；公共WRF/HDF位于FY3G根目录的data目录，只读使用。`DOTLRT_P3ICE`（原Integrated）及 `DOTLRT_P3ICE_Plus`（原V2）为独立保留项目，不进入或借用其资产。

历史上用于整合的迁移实验和球形链P3接入项目，以及旧名称的退役/备份事件，见§2历史记录；这些旧路径不代表当前运行依赖。

---

## 1. 项目目标与范围

- **要解决的问题**：把 DOTLRT 前向模型中的冰相从"WSM6 式冰/雪/霰类别拆分"迁移为**P3 单冰相参数化**（本机双矩 P3），并用 MWRI 亮温观测检验其微物理合理性。
- **P3**：Predicted Particle Properties（WRF 的 P3 微物理方案）——冰粒子由总量+数浓度（双矩）描述，凇附度 Fr 连续变化，质量-粒径关系 m(D) 分四段。
- **MPH**：本项目的多习性模式（multi-habit per level）。在 P3 PSD 之上对 seg4 按冻结的 v2 微物理规则逐层选择34种纯冰候选习性，默认通过 `mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_V1` 计算亮温；seg2 保留 L3 冻结规则。
- **不是**重新实现 WRF 微物理：WRF 输出（q/N/qr/qg 等）只读使用，PSD 参数在 MATLAB 侧用 P3 双矩查找表重建。
- **实验输入**：现有 WRF 与观测，不要求新时次 WRF；补跑同步 WRF 不是继续推进的前提（作为已知混杂因素记录）。

## 2. 项目当前状态

- **2026-11-03 CH1/2频率修正**：按用户授权，将海洋及SeaLand入口的实际RT路由、FASTEM/TELSEM2查询、旧配置表及通道标签统一为10.65 GHz；其余24通道的中心频率、双边带与极化已按[NSMC官方表](https://www.nsmc.org.cn/nsmc/cn/instrument/MWRI-RM.html)核对。新成品增加 `_F1065.mat` 标记，原10.0 GHz成品及原验收记录保留；新旧缓存身份由代码摘要及实际频率区分。CH23仍沿用已批准的165.5 GHz冰散射光学节点，气体吸收与地表按164.75/166.25 GHz计算；这是既有光学近似，不能概括为所有内部光学频率均逐边带精确匹配。平台快照尚未同步。
  - 修改前后冻结基线均通过；3个海洋像元×26通道在两个新入口间逐位一致。相对原10.0 GHz结果，CH1/2海洋样本最大变化分别1.72224/2.24651 K，1个陆地像元分别0.00843/0.03266 K；所测CH3—26逐位不变，RT失败数0。新频率下2-worker的CH1/9/19/23/26与串行逐位一致。新旧频率缓存区分检查通过，5个历史成品SHA-256未改变。详见 `logs/frequency_1065_20261103/report.json`；这些改变量不是精度改善证明，未重跑整场或更新历史科学评价指标。

- **2026-11-03 新增独立海陆入口（有限样本验证，平台暂未同步）**：`DOTLRT_FY3G_MWRI_Main_SeaLand.m` 使用原 FASTEM-6 海洋路径与官方 TELSEM2 月气候态陆地发射率，陆地温度为 WRF `TSK`。原海洋入口、vendor、冻结 LUT/MEX/选择阈值不变；仍使用 G16、34槽底层库、fast8、8流、8 µm 光学积分、60层及低频HG/高频MPH。陆地按 HGT 将模式层与观测高度统一到当地地表基准，拒绝地下层/非法廓线；海冰、可识别内陆水及缺失图集不填补。新入口独立使用正午计时基准，核对全轨首尾时间≤5秒。官方模块对70°/80°的计算已获用户确认，成品明确标记超出readme所述0—60°范围；未修改官方公式。
  - 验证：冻结基线通过；海洋3像元×26通道原始亮温/掩膜及逐层习性编号逐位一致，max|ΔTB|=0 K、RT失败数0；无雪陆地、积雪陆地和海岸各1像元×26通道通过，透明冷大气/黑体地表边界误差0 K；独立官方向量接口对照发射率差0≤1e-10。2-worker海陆入口测试的CH1/9/19/23/26与串行结果逐位一致，12-worker未实测。跨月、V/H、双边带表、缺测、时间异常、缓存重放及成品重载测试见 `tests/sealand/` 和汇总 `logs/sealand_20261103/validation_summary.json`。这些是当前单场景的有限像元测试，没有运行整场，未完成独立多场景科学精度验证，也未验证完整真实海洋足迹的卷积回归。
  - 资产位于 `data/telsem2_v1/`（约377 MiB），`manifest.json` 记录官方来源、编译命令、原始包及逐文件SHA-256和版权声明；独立Fortran工具不替换RT MEX。新增结果位于本Pro `results/sealand/`，包含地表分类、月份、V/H发射率、失效原因、海陆/积雪分组统计和角度扩展说明，不覆盖历史成品。
  - **保留限制**：TELSEM2为0.25°月气候态，并非当天积雪/土壤/植被模型；不含坡度、漫反射或雪层传输。首次SeaLand验收曾保留CH1/2的10.0 GHz；上方后续修正记录已将当前代码更新为10.65 GHz。旧 `logs/sealand_20261103/` 报告对应当时版本，不重写成新频率的验收结论，不能将26通道接通等同于全部通道精度通过。

- **2026-10-25 已取消15轮后续扩库实验，恢复并保留G16为当前最佳配置**：以GitHub远程main与本地一致的 `53abafb5ffe30eb100b0eb5455adeb59e45c62cc` 为代码基准；默认 `habit_family='G16'`，保持fast8、8流＋8 μm、60层、海面及低频HG/高频MPH。生产主程序、选择器、LUT和生产MEX原本即与G16基准一致，本轮不改物理规则或科学阈值；移除后续15轮实验私有代码、测试、诊断结果、日志和新增等质量MEX，保留G16运行依赖、正式结果与基线夹具。34槽LUT/H34内核属于G16运行所需的资产，G16只使用许可的16种全局编号，不能误删或改成16槽。当前最佳是已测试配置中的选择，不代表普遍最优；1月13日高频平均h=0.489885481352，既有三项G9冷尾门槛未通过的限制保留。两个场景的正式G16亮温仍位于各自公共场景目录。清理前已做独立文件备份并逐文件校验，记录见 `logs/g16_restore_20261025.json`；回退后冻结基线及串行3柱×26通道G16回归通过，max|ΔTB|=0 K≤1e-8 K，逐层编号及低频HG掩码/有效亮温逐位一致；MATLAB退出码0，未启动整场或任何新实验。

- **2026-10-21 用户指定默认候选模式为G16**：主程序配置区使用 `habit_family='G16'`，可选G9/G16/G27/G34；底层 `habit_count=34` 保持不变。G9为原九种，G16追加七种聚合体，G27追加十八种单晶，G34为全部候选。此为用户指定的配置切换，不改变下述冷尾验收结论，也不代表多场景精度已验证。
  - 验证：冻结基线通过；`test_habit_mode_config` 四模式数量/编号、默认G16、G34兼容、非法模式拒绝及旧内核控制配置通过；`test_habit_family_trial('unit')` 通过。`test_tb_product_large('scene')` 串行三柱26通道相对既有G16参考max|ΔTB|=0 K≤1e-8 K，逐层ID、紧凑保存及重载复用通过，报告 `tests/tp3731e928_3ff4_4f2d_98d3_b77e3d47a3f5/report.json`；未启动整场。

- **2026-10-21 第二阶段两组整场及h/冷尾比较已完成**：任务 `results/habit_family_stage2_savefix_20261020_17jq886b/` 于北京时间2026-10-21 05:52:30结束，`status.json` 为complete。G16/G27均完成492×100网格、全部26通道并成功保存与校验，RT失败数均为0；各使用12 Workers、串行调度两组，MATLAB运行分别10924.80/10963.15秒，总流程约6小时6分钟。受保护输入和本轮记录的计算源码校验值未变，16个低频HG通道的卷积前/后有效掩码及有效亮温逐位相同。
  - 最终亮温为该目录 `G16/DOTLRT_TB_20240113_1844_1150to1250_MPH_ARTS34_G16.mat` 与 `G27/DOTLRT_TB_20240113_1844_1150to1250_MPH_ARTS34_G27.mat`，各约35.7 MB；包含最终 `TbMap`、未卷积 `TbMap_raw`、有效掩码及紧凑习性/来源记录。四组比较见同目录 `metrics.json`、`channels.csv`，逐通道使用四组共同有效样本，h定义、240 K条件阈值及预设门槛未改，没有用OMB验收。
  - 本场景的G16在全部10个高频通道h均低于G9；G27则没有高频通道优于G9，与G34接近。高频h简单平均为G9/G16/G27/G34=0.517142/0.489885/0.886579/0.883847，仅作描述，不替代逐通道验收。CH9的h依次为0.374356/0.340258/1.027416/1.025923；CH23为0.419976/0.385591/0.819439/0.820779；CH26为0.466975/0.440561/0.738030/0.736769。该结果支持优先继续研究聚合体扩展，而非直接采用全部新增单晶候选，不能据单场景认定普遍优越。
  - G16未通过预设冷尾门槛：CH9的TB<240 K条件均值绝对误差为3.2914 K，G9为2.1254 K；CH26的1%分位数绝对误差为4.0681/1.5868 K，条件均值绝对误差为2.2139/0.2874 K（G16/G9）。CH9的1%分位数和CH23两项尾部指标改善，因此不能概括为所有冷尾指标均恶化。G16与G27本场景的综合门槛均为未通过；默认G34保持不变，不自动更换候选、不放宽门槛，后续需物理归因及第二个独立P3场景验证，尚未执行这些后续工作。

- **2026-10-20 整场保存限制修复记录（重算现已完成）**：`p3_tb_product` 仍按原MATLAB字节流和MD5定义校验，但以8 MiB分块传入Java，避免单次数组传输限制；未修改冻结的公共 `p3_hash_value`。实验驱动整场分支设置 `pin_result=false`，使用既有紧凑习性记录，保留每层最终ID及映射，不重复保存庞大诊断表；数值、选择规则、LUT及MEX不变。
  - 验证：既有保存/复用/篡改拒绝单元检查通过；小数据新旧MD5一致。合成492×100×26数据生成2,170,511,080字节序列化流，成功复现旧Java限制，修复后完整保存、重载、复用均成功，摘要与独立文件流MD5相同，亮温数组差0 K。真实G16三柱26通道集成保存回归差0 K≤1e-8 K，紧凑记录的逐层ID与第一阶段完全相同，只产生一个最终MAT；其约57 MB序列化流的摘要与旧实现一致。压力测试临时大文件退出时已清理。报告见 `logs/product_digest_fix_20261020.json` 及其中引用的三个测试报告。
  - 重算目录 `results/habit_family_stage2_savefix_20261020_17jq886b/` 由服务器atd任务2启动，原监督PID93803，任务现已完成且进程退出，结果见本节顶部。实际并行池为12 Workers，原生线程限制为1；从G16整场重新计算后执行G27及共同掩码上的h/冷尾比较。旧失败任务没有可续算文件，旧目录、日志及已有参考结果均保留，新任务未覆盖旧结果。

- **2026-10-20 第二阶段上次重算在保存时失败**：目录 `results/habit_family_stage2_retry_20261020_r5plnlpl/` 的G16全部26通道运算已完成，但保存前整体摘要调用触发 `MATLAB array exceeds an internal Java limit`，最终MAT未生成，G27未启动。实验驱动的 `pin_result=true` 同时保留了重复逐层诊断表，放大了保存负载；本轮已作上述存储修复，不归因为RT数值失败或OOM。该旧任务状态为failed。
  - 本次由服务器已有的 `atd` 服务启动（任务1，启动时间2026-10-20 19:27北京时间），监督PID142122；已通过进程祖先链确认归属atd，独立于聊天执行会话。两个方案串行调度，每个MATLAB并行池配置12个Worker，已从G16连接日志确认实际Worker数为12；OMP/OpenBLAS/MKL线程均限制为1。不恢复任何历史暂停进程、不安装依赖、不自动重启失败任务。
  - 当前阶段、进程及错误查看该新目录的 `status.json`，调度记录见 `launch.json`；`G16.log`、`G27.log` 分别记录对应方案计算。状态文件需结合进程和日志确认存活，监督进程被外部终止时文件可能滞后。两组整场及h尚未完成，不能将启动成功写成验收通过。输出布局与下方第二阶段约定一致，全部实验产物留在本项目新任务目录，不覆盖已有结果。

- **2026-10-20 第二阶段前次整场运行中断记录**：检查确认监督进程及MATLAB启动进程均已不存在，G16日志完成CH1–18后停在CH19启动处，G27尚未启动；未生成最终整场MAT或h比较报告。`status.json` 已由过期的running更正为interrupted；日志无明确退出原因，不能判为OOM，未自动重启。G34默认候选不变，测试覆盖项 `habit_family` 仅限制seg4选择，复查后恢复全局编号，RT继续使用完整34种LUT。冻结基线通过；接入后的G34/G16/G27三柱26通道相对第一阶段结果均为0 K≤1e-8 K，选择编号一致；h定义的4项测试和阶段二比较逻辑的3项测试通过，已有G9/G34的26通道h重新复现。来源审计确认旧/新 `p3_scene_atmosphere.m` 仅相差缓存开关，数值构建段逐字相同；比较只接受这两个已审计校验值，未知版本仍拒绝。
  - 当前任务目录 `results/habit_family_stage2_20261020_NLynmZ/`；`status.json` 是实时阶段与失败状态，`G16.log`、`G27.log` 为对应运行日志。启动时为G16阶段、监督进程PID27366，按G16→G27顺序计算同一场景492×100像元、全部26通道；每次最多12 workers、原生线程数限制为1，不恢复历史暂停任务。启动器已修复服务器Python不支持 `Path.is_relative_to` 的兼容问题，未改变计算或评价规则。
  - 整场输入、60层、海面、8流、8 µm、低频HG/高频MPH及波束卷积保持与既有G9/G34结果一致。实验MAT仅保存到上述任务目录的G16/G27子目录，文件名带对应候选组后缀，不覆盖公共场景结果、不生成场景断点或预处理缓存。两组均成功后自动写入 `metrics.json` 和 `channels.csv`：按四组共同有效样本计算h及未经卷积的h，核对低频HG逐位相同，比较CH9/23/26的1%分位数和TB<240 K条件均值。失败即停止后续阶段，不自动重启；此时不能报告整场验收通过。
  - 当前只有整场前验证完成，整场亮温及h结论仍待运行结束。单场景通过也不允许切换默认方案，仍需第二个独立P3场景验证。监督进程在完成时检查受保护输入及本轮计算源码校验值，期间勿修改正在使用的主程序、候选映射或实验驱动。

- **2026-10-20 候选类别隔离实验第一阶段完成（12柱，非整场）**：新增测试专用驱动 `tests/test_habit_family_trial.m`。使用当前通用WRF输入，保留扫描线34的视场1/260/268，再按S2冰水路径和冰质量加权凇附比例的三分位交叉分层，各非空单元取按 `(fov,line)` 排序的中间像元，共12柱。抽样不读取观测亮温；原三柱为一个复查批次，其余各为单柱批次，复查百分位据此计算，不能视为整场选择表。全部26通道、60层、海面、8流、fast8和8 µm光学积分；串行，不卷积。
  - **四组定义**：G9为原九种；G16追加ARTS ID17/19/23/26/30/32/34七种官方Aggregates；G27追加18种官方SingleCrystals；G34为全部34种。分类通过官方来源路径核对，不按名称推断生长条件。G16/G27仅在选择时使用紧凑子集，复查后映射回原全局编号，RT仍用完整34种LUT；seg1–3、阈值、并列、质量重归一化及回退规则不改。
  - **验收**：原三柱G9与原九习性主程序的选择编号相同；12柱G9对原九习性内核、G34对当前主程序的最大亮温差均为0 K≤1e-8 K。四组有效掩码一致，16个低频HG通道差0 K；CH1/2各有一个原始无效像元，仍保留为无效，未补算。609条同网格最小匹配指标的精确单调性检查通过；新增候选编号未越出许可集合。受检主程序、选择/复查源码、LUT及MEX前后校验值不变。
  - **相对G9的未卷积亮温变化**：G16范围为−10.587078～+0.021438 K，G27为−59.386884～+0.077611 K，G34为−59.391000～+0.017729 K。两传感器组累计改变的层编号数分别为89/138/149；原回退转为非回退的层数为23/20/27，反向变化为2/0/1，不能把回退减少视为精度提高。CH23样本平均差分别为−2.314717/−10.347008/−9.935173 K。G27在该样本重现了接近G34的强降温，支持新增单晶类是重点排查对象；G16仍有约10.6 K降温，尚未证明其观测匹配更好，组间影响不能线性相加。
  - **交付与复核**：唯一诊断MAT及JSON摘要为 `tests/tpcfeb65df_2d4b_492b_9256_3e154222b056/diagnostic.mat`、同目录 `summary.json`，分别约7.1 MB和5.6 KB；MAT包含每层选择指标/覆盖率/r、全局编号映射、物理输入和CH9/23/26逐层光学诊断，光学诊断与亮温同为8 µm。通过运行耗时2100.69秒，不含此前驱动排错及后处理；内存H/V复用影响计时，不作组间性能排名。测试捕获隔离和缺测掩码已修复，临时诊断目录退出时清理；不产生逐组场景缓存。可运行 `test_habit_family_trial('unit')` 检查编号和索引，或 `test_habit_family_trial('verify','tests/tpcfeb65df_2d4b_492b_9256_3e154222b056/diagnostic.mat')` 复核匹配指标单调性（先 `addpath('tests')`）。
  - **边界**：第一阶段未修改默认G34、生产主程序、物理规则、MEX及既有结果，未读取保留的Plus项目，也不计算h或做观测排名。后续G16/G27整场授权与执行状态见本节上方第二阶段记录；仍需第二个独立P3场景验证后才能考虑默认切换。

- **2026-10-20 用户提供的Pro/Plus完整场景结果已完成单场景h对照后处理**：仅读取 `20240113_1844_1150to1250` 的 `DOTLRT_TB_..._MPH_ARTS34.mat`、`DOTLRT_TB_..._MPH.mat` 和 `TA_obs_...mat`，没有启动RT或进入Plus项目。h为直方图失配量，越低越好，0最佳，不是百分比。使用26通道逐通道共同有效样本、波束卷积后的TbMap作为主结果，沿用0–400 K/1 K箱、log10、空箱0.1与观测非空箱归一化。两结果的观测和本征网格完全一致，WRF/HDF/盐度来源校验值及所检共同物理资产一致，均为8流/8 µm和波束卷积；跨项目input_identity包含代码/LUT/绝对路径，故不要求相等。三个输入文件前后MD5不变。
  - **结果**：10个高频通道CH9–10/19–26中，Pro的h全部高于Plus；16个低频HG通道模拟结果及h完全相同。高频h简单平均为Pro 0.883847、Plus 0.517142（仅作描述，不另设总体验收定义）；CH9为1.025923/0.374356，CH23为0.820779/0.419976，CH26为0.736769/0.466975，以上均按Pro/Plus顺序。未经卷积的10个高频h也全部为Pro更高，因此当前差异不能仅归因于波束卷积。
  - **冷尾诊断**：CH23各分布自身TB<240 K的条件均值为观测207.799 K、Pro184.814 K、Plus210.931 K；对应样本数5073/5314/3630，非逐像元OMB。其1%分位数为173.928/132.348/181.370 K，支持Pro在本场景产生过冷尾部。不同通道及尾部指标仍须逐项审查，h不能判断空间位置正确性。
  - **报告及边界**：全26通道表、来源/掩码/原始h和冷尾指标见 `results/h_Pro_Plus_20240113_1844_1150to1250__vhivxgs/channels.csv`、同目录 `metrics.json`，四个代表通道的分布图为 `distributions.svg`。既有h函数的4个测试及真实数据同源/共同样本/低频相同检查通过；未修改h定义、模拟代码或默认配置。此结果只支持该场景Plus的分布匹配更好，不构成多场景结论。下一步应基于物理依据研究凇附度、温度、密度及尺寸适用范围的候选约束，并用独立场景h验证；本轮没有按h或OMB调整习性/阈值。

- **2026-10-20 ARTS34强散射降温归因实验完成（三柱，不代表整场或观测精度）**：新增测试 `tests/diagnose_arts34_cooling.m`；固定扫描线34、视场1/260/268、26通道、8流、不卷积，串行完成A/B/C/D、41层替换、按习性/回退分组恢复、累计恢复及8组选择/光学积分对照，耗时1348.4秒。只保存一个诊断MAT和一份JSON，报告为 `tests/arts34_cooling_tpd40fe828_44ef_4eb8_a728_aa852184e85d/summary.json`，完整数据在同目录 `diagnostic.mat`。主程序、默认配置、受检LUT/映射/冻结表及MEX前后校验不变，未编译MEX、未启动整场。
  - **主要致冷候选**：恢复ColumnType1（内部15/ARTS7）对应层的旧编号，CH9最大升温25.938429 K；恢复ThickPlate（内部22/ARTS15）对应层，CH23/26最大升温10.197729/11.489346 K；ShortColumn（内部20/ARTS13）的最大影响为6.580894 K。这些是分别替换的反事实结果，不能线性相加或直接解释为贡献百分比。
  - **机制证据**：视场268第18层，匹配指标由0.450155改善到0.200005，但89 GHz的4 µm参考诊断中，seg4质量相同，质量归一化后的Ksca由1.1723e-4升至2.5191e-4 m^-1，g由0.49690降至0.23356；r仅由0.94315变为1.0157。第22层的ThickPlate同样伴随散射增强及g降低。现有密度匹配指标没有约束这些光学变化，r接近1也不意味着亮温更接近观测；本轮不修改选择规则。
  - **排除项与范围**：A/B/C以及D对历史34种参考的差均为0 K≤1e-8 K，全部变化层恢复后差0 K，低频HG差0 K；单独恢复原回退的13层，最大影响仅0.264305 K。34种4/8 µm积分差最大0.114650 K，选择网格加密后最终编号不变；九种加密有1层编号变化，亮温影响约1.07e-10 K。上述结果支持本样本的主要差异来自新习性选择，而非内核接入、回退减少或积分近似。
  - **LUT审计及未决项**：实际选中的9种新增习性共316个原始SSD文件（合并相同精确Dmax后309档）校验、官方身份及光学重建检查通过，重建值逐项一致；冰球200档保留。917 kg/m³质量口径相对官方Dveq/质量的916.7 kg/m³约有0.0327%差异，是沿用的口径，未修改，未另测其ΔTB。原生光学诊断为4 µm参考、约5位有效数字，ASCII单字符ID超9显示星号，报告按强制输入ID关联，不改MEX。本轮未做整场归因或h分布观测验收，不能据此判定Plus在所有场景更优；后续需要物理适用性约束的独立方案及更广样本验证。

- **2026-10-20 场景存储改为内存复用＋单个最终MAT**：正式运行不再写场景大气、PSD/习性或逐射线HV缓存，不创建新场景索引、独立冻结MAT/校验文件或内部亮温副本。来源、实际习性和内容校验信息嵌入最终亮温MAT；共享Mie表及原有文件保留。真实三柱26通道相对改造前max|ΔTB|=0 K≤1e-8 K，习性一致，仍74次RT/26次复用；2-worker的89V/H检查为3次RT/3次内存复用、差0 K。两个不同日期的单像元合成场景各只新增一个MAT，完整结果复用及失败/损坏拒绝检查通过。未启动真实整场、未编译MEX，整场内存峰值尚未实测；交接见 `logs/memory_output_handoff_v1.json`。

- **2026-10-20 Pro ARTS34 扩库已完成有限样本验证并设为默认**：原九种编号/数值保持，追加25种官方 TOR 冰习性；新冰态 BrownFrancis6ColumnRosette 的实际 ARTS ID 为36（用户已批准纠正原计划 ID37），内部编号34。冰球保留200个精确尺寸，禁止用取整文件名合并。默认仍为8流＋8 µm、fast8初选/复查、60层、海面、低频HG/高频MPH。四个新命名 H34 MEX 均已编译并通过 ID0–34/非法35、超过40档/200档、旧九种和三柱26通道S1/S3控制测试；旧39个数值源码及8项冻结资产校验不变。九习性三柱26通道及200行补零回归 max|ΔTB|=0 K ≤1e-8 K，72层选择逐项一致；34种相对九种最大差29.931917 K（CH9），41个层选择改变，低频HG差0 K。该变化属于扩库模型影响，尚不能证明观测精度提高；未启动整场、未做h分布验收。真实样本及缓存/完整复用证据见 `tests/habit34_scene_v1.json`，边界证据见 `tests/habit34_native_v1.json`；完整交接见 `logs/arts34_handoff_v1.json`。本轮仅LUT构建用8 workers，数值测试串行；主程序原32 workers配置未改。

- **2026-10-20 README与现有Pro代码对齐**：修正入口/默认配置、ARTS34接口、子集计算、完整结果复用、缓存保留、输出位置及暂停授权边界；旧版本记录标为历史。本次仅修改文档，不改代码、资产或数值规则，不运行计算。

### 历史来源与验证记录

以下为复制、重命名及旧版本的历史记录，其中“当前”“默认”“续算”“自动清理”均指记录当时的版本；不作为现有 Pro 的运行指令。现有配置、缓存保留和输出位置以 §4 为准。保留项目的当前访问边界以工作区 AGENTS.md 为准。

- **2026-10-19 V2 RT 三项候选小样本验证完成**：按优先级完成亮温专用、6/4 流和 8 µm 光学积分测试；仅新增两个独立命名 MEX，39 个继承数值源码未变。默认路径三柱 26 通道与本地冻结参考差异 0 K；亮温专用 8 流/4 µm 同样为 0 K，实测约 1.01–1.06 倍。减流最大通道变化 10.48/13.53 K，收益不明显，不建议采用。推荐继续评估 8 流/8 µm：同轮 MEX 阶段约 1.96 倍，最大通道差 0.063253 K、95% 分位 0.019050 K；低频 HG 数值不变。三个候选组合的主入口结果与直接 MEX 重放差异均为 0 K，完整结果复用与真实续算 1 行通过；最终缓存辅助函数的流数/MEX 隔离和 H/V 共用检查通过。实际 0 workers，未启动或恢复整场，未按观测调参；未验证新场景整场、h 或候选 S1/S3 模式，不把样本差值作为整场误差上界。用户随后批准将主入口默认切换为 `rt_profile='tb_only_dd8'`、`rt_num_streams=8`（8 流＋8 µm）；仅切换默认配置，未启动计算。参数与实测表见 §4，来源、构建和交接见 `logs/rt_optimization_v1_plan.json`、`logs/rt_optimization_v1_build.json`、`logs/rt_optimization_v1_handoff.json`。

- **V2 独立性核验通过（2026-10-19）**：复制的 1,227,937 个文件逐文件 MD5 一致，无跨项目硬链接或符号链接；原项目复制前后元数据快照一致，主程序、数值源码、MEX 与 LUT 字节未变。四个继承场景索引改名保留为 `index.inherited_from_original_20261019.json`，由 V2 新建归属本目录的索引，未放宽归属校验。冻结基线通过；三柱 26 通道实际 74 次 MEX 调用，max|ΔTB|=0 K ≤ 1e-8 K，完整结果复用和真实中断后复用 1 行断点通过。系统文件访问跟踪记录中原项目访问次数为 0。实际 0 workers，未启动/恢复整场、未编译 MEX；后续优化尚未实施。完整证据与外部备份路径见 `logs/v2_clone_handoff_20261019.json`。

- **2026-10-19 V2 独立副本**：本目录完整复制自同级 `DOTLRT_P3ICE/`，逐文件 MD5 与独立 inode 核验后，仅调整测试与分析路径、测试临时目录、V2 进程池状态名及索引入口；主程序、数值算法、MEX、LUT 与旧结果字节不变。后续提速只在本目录进行。日常入口仍为本目录的 `DOTLRT_FY3G_MWRI_Main_Ver8.m`，新缓存与结果落本目录；公共 WRF/HDF 输入保持只读。两项目请使用独立 MATLAB 进程，不在同一会话混用路径/并行池。复制来的历史日志、暂停 PID、报告内绝对路径属于原项目历史，不代表 V2 已运行这些任务，不得据此恢复计算；测试读取历史参考时映射到本地副本，不重写历史资产。核验证据见 `logs/v2_clone_handoff_20261019.json`。以下其余状态记录为复制前沿革。

- **2026-10-19 场景缓存生命周期已接入并通过小样本检查**：日常仍运行唯一主程序。新任务缓存集中于 `data/scene_work/<场景>/<方案>/<运行身份>/`，成功正式任务先验证并登记最终结果，再自动清理其大气、PSD/习性、H/V 亮温缓存及断点；预览不触发清理，失败/中断/PIN 和有引用的旧预览工作数据保留。已完成的同场景/方案无保护旧工作缓存可随正式成功清理。默认保存紧凑习性/来源记录，实际习性 ID、像元索引和有效标记无损保留；共享 Mie 表、LUT 和全球盐度不动。派生缓存不再混入物理输入身份，完整结果复用不会先重建大气。合成产物验证了成功清理、失败续算、无缓存结果复用、保护/归属/软链接边界和延期清理；真实小样本紧凑/完整记录亮温与旧真实场景三柱 26 通道均 max|ΔTB|=0 K ≤ 1e-8 K，实际习性逐位相同，真实中断后复用 1 行并完成，失败调用 scratch 已清理。基线和入口 4 项检查通过。实际 0 workers，未运行整场；自动正式结果清理仅用合成产物验证，不冒称跑完真实整场。生产默认 32 workers 保留，旧混合缓存、冻结资产及暂停任务不动。交接 `logs/scene_lifecycle_handoff_20261019.json`，修改前备份 `/home/heym/backups/FY3G/before_scene_lifecycle_20261019T044846Z/`；原静态清单不覆盖。


- **2026-10-19 通用场景盐度来源已对齐原球形方案**：根据用户纠正，默认使用 Integrated `data/SSS_global_0.5.mat`，与原球形方案源文件 MD5 一致（`9ba84c70efddecd93787768bd60d8613`），是独立副本，无须逐场景另备盐度。保持原二维全球网格、spline 插值及负值截零，海面模型和 60 层不变；显式盐度文件/常量覆盖选项保留。12 个网格测试点及向量查询与原始球形函数逐位一致，检查的冻结 S2 盐度差 0 PSU ≤ 1e-10 PSU；默认全球盐度的两个合成场景、其中一个全 26 通道小样本、缓存隔离/复用及输入拒绝检查通过，0 失败、实际 0 workers，未启动/恢复整场、未编译 MEX。旧场景仍沿用冻结输入兼容路径。交接 `logs/global_salinity_handoff_20261019.json`；前一交接中“盐度必须另行提供”的政策由此记录取代，旧记录保留追溯。


- **2026-10-19 通用场景输入已接入并通过小样本验证**：仍直接运行唯一主程序，支持自动/显式选择兼容 HDF/WRF P3 文件、实际扫描时间、不同扫描切片、按场景独立的大气输入缓存及完整性检查。60 层、海面配置、低频 HG/高频 MPH 路由、选择门槛与积分精度不变，默认旧场景保留冻结兼容路径。两个合成新场景覆盖 3/2 行短切片，其中一个单像元全 26 通道真实 RT 无失败；原生 WRF/配对 NCL 温湿度、5 项输入/缓存拒绝检查、场景隔离和完整结果复用通过。旧真实场景三柱 26 通道 max|ΔTB|=0 K ≤ 1e-8 K，真实中断续算及复用通过；入口 4 项检查通过。全部实际 0 workers，未启动/恢复整场、未编译 MEX，生产默认 32 workers 保留。初版曾要求显式盐度输入，后续已修正为默认沿用原球形全球 SSS 数据；旧逐像元盐度保留。尚未验证其他真实新场景的整场结果或 h 精度。用法见 §4，交接 `logs/generic_scene_handoff_20261019.json`；修改前备份在 `/home/heym/backups/FY3G/before_generic_scene_20261019T035246Z/`。原静态清单仍是历史快照，不覆盖。


- **2026-10-19 scratch 最小清理**：已核对引用、进程 cwd/打开文件/命令行及环境后，清理 3 个已结束运行的 client/pool_jobs 临时目录与 5 个仅供查表重建诊断输出的 allfreq_rebuild_node 中间 MAT，共 413 个文件、593515 字节。删除前完整备份到 `/home/heym/backups/FY3G/scratch_cleanup_20261019T033806639795Z/`，逐文件 MD5、大小、类型和权限一致。softmie_tables_v1/ 与 tb_cache_speed123_v1/ 两类缓存完整保留；编译快照、有引用或状态未确认的目录、暂存辅助脚本与暂停任务保留。未运行 MATLAB、未恢复计算；保留静态清单不覆盖。


- **2026-10-19 历史预览清理**：20 个无引用、无进程占用的根目录 `DOTLRT_TB_PREVIEW_*.mat` 已备份至 `/home/heym/backups/FY3G/preview_cleanup_20261019T032855839203Z/`，逐文件 MD5 核验一致后删除，合计 95372458 字节。其余 21 个有验证引用的根目录预览、scenes/ 中受保护试算、全部习性冻结记录、正式结果和验证报告保留；未修改索引、计算代码或暂停任务。当前静态清单仍记录整理前版本。


- **2026-10-19 logs 最小清理**：无引用且无进程占用的旧诊断图 `logs/scene_plot_smoke_20261017.png`（50010 字节）已备份至 `/home/heym/backups/FY3G/logs_cleanup_20261019T032135018999Z/`，MD5 核验一致后删除项目内副本；现有 17 个 `.log` 均有文档或任务记录引用，保留全部日志、JSON、编译记录、锁文件及清理明细。未运行 MATLAB，未更改计算代码与任务状态。


- **2026-10-19 archive 历史备份整理**：仅保留测试仍引用的 `archive/retired_entrypoints_20261018T112057Z/`；其余 12 个历史备份目录和 `validated_v4_code_20261016T185505Z.tar.gz` 及校验文件已完整复制至 `/home/heym/backups/FY3G/historical_archive_20261019T031639693554Z/`，逐文件 MD5、大小、类型及权限核验一致后删除项目内副本。下文涉及这些已移出备份的历史路径应在该外部目录下查找；主程序、数值资产与保留的测试参考版本未改。当前静态清单仍为整理前快照。


- **2026-10-19 根目录历史清单整理**：保留 `manifest_source_retirement_20261019.csv` 及配套 `.md5`；其余 8 对历史 `manifest_*.csv`/`.md5` 已逐文件 SHA-256 核验备份至 `/home/heym/backups/FY3G/historical_manifests_20261019T031125136766Z/` 后删除根目录副本。下文历史记录中的旧清单名称均指该备份目录内同名文件；`archive/` 内清单及运行所需校验文件不动。保留清单记录整理前的版本，不因本次 README 更新而覆盖历史快照。


- **2026-10-19 两个旧源项目已按用户授权退役**：`/home/heym/project/FY3G/DOTLRT_P3ICE` 与 `DOTLRT_forward_model_P3ICE` 已移出工作区，在隔离运行通过后删除暂存原目录。独立归档位于 `/home/heym/backups/FY3G/retired_sources_20261019T025338641667Z/`，含两个项目的 tar.gz、逐文件 SHA-256 清单、归档校验值及解包核验记录；285 个文件内容全部匹配。旧路径缺失、恢复 MATLAB 默认搜索路径且备份/暂存目录不在搜索路径时，冻结基线、关闭亮温缓存/完整结果复用的三柱 26 通道与新建 P3 预处理缓存的单柱检查均通过：max|ΔTB|=0 K ≤ 1e-8 K，102 次 RT、0 失败、实际 0 workers，未启动或恢复整场。Integrated 主程序和数值代码未改；原球形项目、公共输入与暂停任务不动。历史参考需要时从独立归档提取，不再依赖已删除的工作区路径。交接 `logs/source_retirement_handoff_20261019.json`，当前静态清单 `manifest_source_retirement_20261019.csv`。

- **26 通道接入已完成并通过有限样本数值验收**：当前唯一日常入口为 `DOTLRT_FY3G_MWRI_Main_Ver8.m`；旧主程序和启动封装已归档；低于 89 GHz 使用原球形 MEX 十输入 HG 接口（phase_matrix=0），89 GHz 及以上使用 P3 MPH。低频 16 组全部 8 输出相对原程序逐位 0 K；高频 17 个频率、204 组 H/V 完成回归；三像元逐通道参考核对与重放通过，默认配置的共同有效像元 26 通道全部有效、重放新增 0 RT。记录 `results/all_channels_integration_20261017.json`。整场依旧暂停。

- **当前主程序**：直接打开 `DOTLRT_FY3G_MWRI_Main_Ver8.m`，在顶部“用户配置”修改参数后点击运行。默认全 26 通道、fast8（初选 8 µm / 复查 2 µm）、32 workers（用户当前配置，推荐 12）、continue；低频为原球形 HG（phase_matrix=0），高频为 MPH、光学积分 4 µm、FAST_CACHE_V1。同输入 H/V 与有效习性相同方案复用亮温，Mie 表按原始频率与二进制身份持久保存。176.31/190.31 GHz 已批准查表（仅这两个频率 max=0.2 K / median=0.012 K），原冻结参考容差不改。历史 `run_p3_scene*` 已从主目录移入归档，旧版本测试通过 `tests/p3_test_scene.m` 访问，日常运行不需要配置结构体或其他启动脚本；整场暂停。
- **当前运行入口与进程上限**：日常直接运行 `DOTLRT_FY3G_MWRI_Main_Ver8.m`；推荐 12、上限 32 workers（2026-10-18 用户调整：12 仅为推荐默认，不再禁止增大）。主脚本自身调用资源设置，缺省值与会话池首选数为 12，空闲超时 1440 分钟；>32 的请求限制为 32。被暂停的历史对照任务为 CH23+CH9、492×100、500 像元/块、continue、统一卷积；历史逐位并行基准覆盖 4/8/12。原冻结脚本仅供历史复现，优化版使用独立内容标识，不直接沿用旧身份断点。
- **历史场景结果（2026-10-16）**：整场景规则降采样预览（920 RT+3 哨兵，2026-10-16）——源项目已退役，文件保存在上述独立备份的归档成员目录
  `DOTLRT_P3ICE/results/`（`DOTLRT_TB_3km_MPH_20240113_1844_1150to1250_1150to1250.mat`、
  `MPH_20240113_1844_1150to1250_CH{9,23,26}.png`）与代码打包 `DOTLRT_P3ICE_code.tar.gz`；
  本目录已有软球参考及本轮新增验证产物（见 §9）。全分辨率 89V 已启动并行化验证后**被用户叫停**（prep 完成、RT 未开始，临时缓存已清理）；这是历史运行状态，本轮整场对照的最新状态见下一项。
- **2026-10-17 修复进度**：第 1–4 项已修复并通过针对性检查；第 5 项真实 RT 重复中断、完整续跑、零 RT 重放及最终选择表一致性已通过（logs/real_scene_resume_20261017_v2.log）。第 6 项旧 LUT 失败（max 0.311 K），V2 通过 MPH 但未通过 S1 配置，V3 未验收中止，V4 边界、MPH 严格回归（max 0.0321612 K）与 CH9/CH23 三模式控制对照全部通过（max 0.0470427/0.0929208 K），已设为默认；第 7 项已启动独立长任务：MPH→S1→S3，各 CH23+CH9、492×100 网格、后续推荐 12、上限 32 workers、500 像元/块，原计划完成后自动执行 h 分布验证与 ΔTB 出图；现已按用户要求暂停并转入性能审计。
- **当前计算已按用户要求暂停（2026-10-17 09:02 北京时间）**：旧整场 runner/客户端组 9779、自动接续监控组 141171 均以 SIGSTOP 暂停，内存保留；实际监控 PID 为 logs/recovery_supervisor_job_20261017.json 中的 141171。暂停记录 logs/calculation_pause_20261017.json；CH23 最终预处理缓存已保存，CH9 的 dd/4 复查尚未落盘。后台不会自动继续，不得未经用户恢复指令发送 SIGCONT。后续推荐 12、上限 32 workers。旧运行与接续状态文件均记录 paused_by_user；目前已完成无损优化，用户已批准光学积分 4 µm，合并版本已验收并设为默认；选择器精度和习性阈值不变。整场仍暂停。恢复时按 logs/optimization_handoff_20261017.json 启动验收通过的新任务，不恢复会选择旧 V4 的监督进程。
- **本轮已验收代码快照**：`archive/validated_v4_code_20261016T185505Z.tar.gz`（含当前静态清单、代码、MEX、编译记录和通过报告；大气/WRF 等大输入按清单引用，不重复打包）。
- 哨兵基线（冻结 L3，逐位复现）：89V 中心 TB=127.855881836534（±0.05）、165.5V 中心两边带均值=154.899716818476（±0.01）。

- **2026-10-18 预处理无损提速已接入**：`all_channels` 与默认 `speed123` 主脚本改为一次性拼接习性结果；缓存选择器按原覆盖率门槛提前排除候选、复用固定体积及习性密度。223 组十输出和最终选择 ID 逐位一致；三像元 CH23 相对原预处理参考 max|ΔTB|=0 K、重放新增 0 RT。拼接微基准 7.737157→0.029948 秒，不代表整场提速倍数；PSD、积分网格、阈值与复查规则未改。证据 `results/prep_exact_optimization_tp6acd00aa_3be7_4337_bcc2_f446ef699a5f.json`，备份及状态 `logs/prep_opt_work_20261018.json`。代码身份变化后新建对应缓存，旧缓存不覆盖；未启动或恢复整场。当轮静态快照为 `manifest_prepopt_20261018.csv`，旧清单保留。


- **2026-10-18 快速选择试算档已接入并通过小样本检查**：两个全通道主脚本支持显式 `selection_profile='fast8'`（初选 8 µm、复查 2 µm），当时缺省为 `validated` 的 2/0.5 µm；光学积分维持 4 µm，覆盖率/匹配门槛、复查触发、并列与回退规则不变。4 根代表柱的选择＋复查三次热态中位耗时 1.117724→0.326543 秒（3.4229 倍，仅该阶段），最终习性 ID 未变；三像元全 26 通道共 76 个有效样本相对原档 max|ΔTB|=1.0624035e-10 K ≤ 用户试算目标 1 K，HG 逐位相同，快速档重放新增 0 RT，旧 `all_channels` 入口 CH23 与新入口差值 0 K。报告 `results/fast8_trial_tp3d6794ec_7313_4953_92fa_684939bf372b.json`。用户另批准将 speed123 脚本默认通道由 23:26 修正为 1:26；修正后不指定通道的单像元预览覆盖 26 通道、每通道有效 1 个、重放 0 RT（`results/fast8_default_tpf98ab080_fc76_45e3_b7c4_2afcc2fe56a9.json`）。完整数值对照采用显式 1:26 并保留修改默认值前的脚本快照；最终代码另做默认入口测试。缓存/断点身份纳入选择档位，快速档亮温缓存单列 `scratch/tb_cache_speed123_v1/fast8/`；旧产物保留。该样本不是整场误差上界，未验证整场 h，原 ref.tols 不变；未启动/恢复整场、未编译 MEX。交接 `logs/fast8_trial_handoff_20261018.json`，当轮静态清单 `manifest_fast8_20261018.csv`。

- **历史配置启动脚本已归档**：此前新增的 `start_p3_scene_fast8.m` 已按用户简化入口要求归档到 `archive/before_direct_main_20261018T110032Z/start_p3_scene_fast8.m`，日常直接运行 `DOTLRT_FY3G_MWRI_Main_Ver8.m`。原静态检查记录 `logs/launcher_handoff_20261018.json` 和当轮静态清单 `manifest_launcher_20261018.csv` 保留。

- **2026-10-18 日常入口已统一为直接运行主脚本**：顶部“用户配置”默认全 26 通道、fast8、12 workers、continue，主脚本自行设置资源上限和 1440 分钟空闲超时；无需外部 cfg 或启动函数。直接执行主脚本的单像元默认 26 通道、三像元 CH23 与已有快速版参考 max|ΔTB|=0 K，断点重放新增 0 RT；本轮实际串行验证，未启动整场。报告 `results/direct_main_entry_tp67714fae_e78e_4d35_bb35_e0768281bdc6.json`，交接 `logs/direct_main_handoff_20261018.json`。数值计算主体、MEX、LUT 与阈值未改；旧 `run_p3_scene*` 文件随后已原样归档，历史测试改由测试目录适配器访问；多余启动脚本已归档。当轮静态清单 `manifest_directmain_20261018.csv` 保留。

- **2026-10-18 主目录入口清理完成**：主目录仅保留 `DOTLRT_FY3G_MWRI_Main_Ver8.m`；最新提速版原样更名，旧 3 个主程序和 5 个 `run_p3_scene*` 封装移入 `archive/retired_entrypoints_20261018T112057Z/`，旧启动脚本此前已归档。归档 MD5 与更名前源码身份一致；历史测试、续算检查和 h 对照驱动通过 `tests/p3_test_scene.m` 访问参考版本，生产主程序不依赖此适配器。基线、三组入口保护、结果块拼接与 4 项路径检查通过；直接运行新主程序的默认 26 通道单柱、CH23 三柱相对既有结果 max|ΔTB|=0 K，重放新增 0 RT。报告 `results/direct_main_entry_tp087b1bb1_897c_443b_88f1_177c423e1a87.json`；交接 `logs/entry_cleanup_handoff_20261018.json`；当前静态清单 `manifest_singlemain_20261018.csv`。实际验证串行，整场及监督进程未启动、暂停任务未恢复；未编译 MEX、未改积分或物理阈值。

- **2026-10-18 历史文件清理完成**：经用户批准核对代码、报告引用与进程占用后，删除 812 个文件（36,581,912 字节）及 167 个空目录，包括 6 个无引用的重复预览结果、53 个旧日志、729 个可重建临时文件、8 个字节码文件、3 个根目录诊断输出，以及 13 个与保留文件逐位相同的备份副本。冻结资产、输入、预处理/断点、有效参考结果、暂停进程依赖及约 8.7 GiB 的 Mie 提速缓存保留；唯一源码快照和测试所需归档仍保留。主程序及其数值依赖未改；4 项入口路径检查、26 通道 h 对照 IO、冻结基线、三组入口保护和结果块组装检查通过（实际 0 workers，未启动整场）。删除明细与项目外临时恢复包路径见 `logs/cleanup_summary_20261018.json`，当前静态清单为 `manifest_cleanup_20261018.csv`。旧清单仍作为历史记录；归档中的完全相同备份可按删除明细中的 `retained_equivalent` 找到保留副本。

- **2026-10-18 冻结文件 MD5 外部命令故障已修复**：主脚本冻结保存后的 `system(md5sum ...)` 改为新函数 `p3_write_md5_sidecar`，通过 Java 摘要流在 MATLAB 进程内分块计算，再写入并发布 `.md5` 文件，拒绝覆盖已有校验文件；原冻结函数 `p3_file_md5`、MEX、LUT 与数值路径未改。用户确认保留当前 32 workers。`test_write_md5_sidecar` 与 `test_cache_checkpoint` 退出码 0：在禁用 shell 的测试中，0/3/1,048,832 字节三个已知摘要向量全部通过，含跨块二进制、特殊文件名、原文件不变、缺失文件及已有文件/目录拒绝检查；缓存与断点检查通过。最初两次 MATLAB `fread/ferror` EOF 判断失败，已停止该实现并改用 Java 流，失败日志保留。未启动或恢复整场；用户现场的后续“internal”异常尚未在实际负载下复查。备份 `archive/before_freeze_md5_fix_20261018T121239Z/`；记录 `logs/freeze_md5_fix_20261018T121239Z.json`。代码身份变化后可能生成新的缓存/断点身份，已有缓存和断点未删除。

- **2026-10-18 公共 MD5 校验统一修复（用户已批准修改冻结函数）**：针对 RT 后端身份校验 `cellfun(@(n)p3_file_md5(...))` 再次触发 `bang: read [5]`，公共函数 `functions/p3_file_md5.m` 已统一委托给 `p3_file_md5_inprocess`，通过 Java 摘要流在进程内计算，不再启动外部 `md5sum`；公开调用接口和摘要值不变。用户明确授权“允许，统一修复公共 MD5 函数”，原函数已备份于 `archive/before_common_md5_fix_20261018T123047Z/functions/`。修改后 `test_file_md5_inprocess` 与 `test_cache_checkpoint` 退出码 0：禁用外部命令时，公共接口/内部实现三个已知摘要及本次 RT 的 cellfun 调用模式均通过，输入不变且不生成额外校验文件；现有缓存/断点检查通过。保留当前 32 workers，未启动/恢复整场，未改 MEX、数值算法或阈值；原负载下“internal”错误尚未复查。日志 `/tmp/fy3g_common_md5_applied_20261018.log`，授权及完成记录 `logs/common_md5_applied_20261018T123047Z.json`；旧缓存保留，代码身份变化可能触发新缓存/断点身份。

- **2026-10-19 场景结果管理已接入并通过小样本验收**：仍直接运行唯一主程序，当前 32 workers 配置保留。新产物按场景/方案/配置身份存放，索引记录状态和完整性；同配置 `continue` 校验合格后直接返回原结果，不重复保存。预览默认保留最近 3 次，保护固定引用和显式 pin；正式结果验收后只清理新目录内的已完成断点，失败/中断和旧断点保留，所有冻结记录均保留。合成产物验证了清理边界、预览保护、损坏拒绝与并发锁；实际三柱 26 通道及原主入口单柱/三柱回归 max|ΔTB|=0 K ≤ 1e-8 K，原文件不变的完整复用、真实中断续算和入口保护检查通过。全部实际串行，未启动/恢复整场、未编译 MEX，冻结容差和物理规则未改。既有结果/断点与公共缓存原样保留；本轮不解除单场景输入限制。备份与完整证据见 `logs/scene_store_handoff_20261019.json`，当前静态清单 `manifest_scene_store_20261019.csv`。

## 3. 物理与计算原理（以当前已验证实现为准）

- **低频 HG 路径**：CH1–8、CH11–18（10–37、50–60 GHz）直接使用球形项目 `DOTLRT_FY3G_MWRI_Main_Ver8_batch.m` 的 `phase_matrix=0` 十输入 MEX 调用；同一 WRF P3 输入提供总冰/云水/雨水密度，雪/霰密度保持 P3 的 0，不调用 P3 粒径谱重建、软球查表或习性选择分支。以下 P3 PSD/习性描述适用于高频路径。
- **P3 PSD 重建**（`functions/P3_PSD_reconstruct.m`）：由 WRF 的 qice/qnice/qrim/qibrim+T/p/qv 经 P3 双矩查找表（`data/p3_psd_branch_audit.mat` 的 tab）得 μ、λ、n0（质量闭合口径：n0=q/M_int），逐层输出 p3in(60×5)=[mu lam n0_mass*rho_dry Frime rho_rime]（第 1 行为地表占位，层索引 = level+1）。
- **m(D) 四段**：D≤Dth 实心球 π/6·900·D³；Dth<D≤Dgr 未凇附 0.0121·D^1.9；Dgr<D≤Dcr 完全凇附 cgp·D³；D>Dcr 部分凇附 c4·D^d4（Dth/Dgr/Dcr 由 Fr/rho_rime 迭代求解，收敛 1%）。
- **四粒径段**：seg1（D≤Dth）与 seg3（完全凇附）使用现有软球 Mie；表外/低温边界沿用原在线 `bhmie` 回退。默认高频光学积分为8 µm；窗口仍为 dlo=max(2e-6,dm/50)、dhi=min(0.08,dm·50)。默认 fast8 选择网格为8 µm，复查为2 µm；validated 档为2/0.5 µm。seg2 沿用 L3 冻结规则（`data/habit_selection_map_L3.mat`）；seg4 在 MPH 模式按 v2 微物理匹配逐层选 ARTS habit。旧2/4 µm内核作为历史参考保留。
- **v2 选择规则**（冻结，勿因结果调整）：候选 habit 须覆盖分数 ≥0.5；最小化 `M_rho_psd_s4a`（覆盖内 P3 质量与 habit 等质量体积密度的加权相对差，上限 0.5）；并列依次比 |r_s4a−1|、覆盖分数、库序号（TIE_REL=1e-6）；dd/4 加密复查翻转的层标为数值不稳定、回退 S3（seg4_id=0）。匹配不足（无候选达标）保留 S3 原 habit 并打标 mph_fb。
- **覆盖外回退**：habit LUT 的 Dmax 覆盖之外的档位，用等质量软球 Mie（m_habit:=m_P3）计算，逐像元逐层打标 fb_mfrac。旧九习性样本的历史现象：回退全部为大粒径端（dm>habit Dmax）；SmallBlock/EvansSnow 光学覆盖 0.46–0.61，LargeBlock/IconSnow/LargePlate ≈1.00（离线分析，软球主导层的离线 Mie 与 Fortran bhmie 在大 x 有实现差，光学覆盖率按**下限**标定，见源项目 `results/p3_mph_covcheck.csv`）。
- **质量重归一化**：每段 r_blend = seg_ip3cov/seg_ihabcov（整段混合，回退档质量按 P3 计），Ksca_post = r×Ksca_pre，g 不变；seg1/seg3 的 r=1（定义值）。ensemble 关闭、g 修正（gcorr）关闭（l3f=[1 0 0 1]）。
- **habit LUT**：原 `data/habit_lut_L4.mat` 保留，供质量匹配及原 89/CH23 光学。新 `data/habit_lut_allfreq_v1.mat` 从同一九种 SSD 生成 18 个频率节点（含原 165.5 中心，实际 RT 为 17 个频率），保留原 Dmax/Dveq、温度 190/230/270 K 与五个旧节点值；新增频率从原 SSD 线性插值，不做频率外推。每次 MEX 调用向旧接口提供当前频率的光学切片；不以 89 或 165.5 的光学量冒充 118 GHz。
- **RT 与通道**：mex 内 DOTLRT 求解器（8 流、9 地表角、60 行输入含地表）；每 RT 一次整柱求解，输出 o{1}=[H V]，按通道选择极化。地表为逐像元逐频逐角 calcemis（FASTEM-5 系数文件+FASTEM-6 mex）。通道合成：单频直取；双频=两边带均值（同原程序 `DOTLRT_to_FY3G_MWRI_TB`）；全 26 通道路由均完整合成，包括 CH26 的 176.31/190.31 GHz。极化按场景 HDF Description：CH1–18 为 V/H 成对，CH19–26 全部 V，纠正原辅助映射把 CH19/24–26 取 H 的问题。原观测缺测/QC 无效像元仍保留 NaN，不强行补值。

## 4. 运行流程与命令

当前两入口按[NSMC MWRI-RM性能参数](https://www.nsmc.org.cn/nsmc/cn/instrument/MWRI-RM.html)采用以下中心频率及双边带（GHz），带内仍沿用现有计算方案，未增加真实光谱响应函数积分：

| 通道 | 中心频率/双边带（GHz） | 极化 |
| --- | --- | --- |
| CH1/2 | 10.65 | V/H |
| CH3/4、CH5/6、CH7/8 | 18.7、23.8、36.5 | 各V/H |
| CH9/10 | 89.0 | V/H |
| CH11/12、CH13/14、CH15/16、CH17/18 | 50.30、52.61、53.24、53.75 | 各V/H |
| CH19—22 | 118.7503±3.2、±2.1、±1.4、±1.2 | V |
| CH23 | 165.5±0.75 | V |
| CH24—26 | 183.31±2.0、±3.4、±7.0 | V |

频率修正的验证与新成品路径见 `logs/frequency_1065_20261103/report.json`；原10.0 GHz报告和成品只作历史参考，不自动重算或覆盖。

**SeaLand独立入口**：修改 `DOTLRT_FY3G_MWRI_Main_SeaLand.m` 配置区，或用既有 `p3_run_override` 指定场景。默认最多12 workers；输入只读，成功后删除本次native临时工作区，精确Mie查找表保留。以下是已配对场景的单像元示例，不启动整场：

```matlab
cd('/home/heym/project/FY3G/DOTLRT_P3ICE_Pro');
q=jsondecode(fileread('logs/sealand_20261103/pixels.json'));
p3_run_override=struct('scene_root','/home/heym/MWRI_TB_Platform', ...
    'dataset','ERA5','single_scene',q.scene,'wrf_filename',q.wrf, ...
    'mwri_filename',q.observation,'fov_subset',467,'line_subset',31, ...
    'flag_parallel',0,'num_workers',1,'flag_beam_convolve',0);
run('DOTLRT_FY3G_MWRI_Main_SeaLand.m');
```

- 行号沿用场景名 `(first,last]`：本例场景 `1311to1413` 对应原观测1基1312—1413行，`line_subset=31` 表示选区内第31行；S1/S2定位分别处理。
- 默认成品：`results/sealand/<场景>/<run_identity>/DOTLRT_TB_<场景>_MPH_SeaLand_G16_F1065.mat`。相同身份完整成品通过校验后复用；本入口拒绝overwrite，不影响原海洋入口的覆盖模式规则。
- `surface_states{1/2}` 记录各组像元、地表类型/无效原因、图集月份及身份。`land_index` 关联 `emissivity_v/h` 第一维，后两维是 `frequencies`（GHz）和 `angles_deg`；求解器反射率为1−发射率。`invalid_reason` 使用 `invalid_reason_flags` 位定义，512表示未请求像元。`meta_out.surface_statistics` 采用既有OMB定义分组诊断，不用于调参。
- 官方图集源包保留于 `archive/telsem2_sources_20261103/`；重建工具为 `python3 -B tools/sealand/install_telsem2.py <官方源包路径>`，拒绝覆盖已存在安装。版权说明沿用官方模块，未推定可对外分发授权。

流程：输入/通道检查 → 单个最终MAT的身份/完整性校验及复用 → 在内存准备大气、PSD及最终习性选择 → 旧场景哨兵 → 逐通道RT与内存HV复用 → 卷积/统计 → 原子保存唯一最终MAT。场景中间数据从源头不落盘，不需要计算结束后遍历删除场景缓存。

**Pro 当前入口（2026-10-21）**：直接运行本目录 `DOTLRT_FY3G_MWRI_Main_Ver8.m`，无需新启动器或日常必填参数。默认 `habit_family='G16'`、`habit_count=34`、`rt_profile='tb_only_dd8'`、`rt_num_streams=8`；`habit_count=9` 仅供旧九种内核回归，旧 LUT/MEX 不覆盖。

```matlab
run('/home/heym/project/FY3G/DOTLRT_P3ICE_Pro/DOTLRT_FY3G_MWRI_Main_Ver8.m');
```

- **唯一正式输出**：在输入场景目录（`scene_root/dataset/single_scene/`）保存 `DOTLRT_TB_<场景>_MPH_G16_F1065.mat`；G9/G27/G34对应候选后缀替换G16，均保留 `_F1065` 频率版本标记，不在Pro的results中再存一份。底层 LUT/MEX 容量固定为34种，实际候选集合以模式后缀及内嵌映射为准。MAT内含亮温/掩码、观测与几何、`meta_out`来源及校验信息、`freeze`习性记录；`meta_out.freeze_file`和scene_workspace为空，`selection_storage=embedded_freeze`。`meta_out.habit_mapping`保存内部编号与ARTS ID映射。像元子集保存在本Pro的 `results/subsets/<场景>/<身份>/`；capture_rt_fixture测试保存在 `tests/tb_only_artifacts/<身份>/`，不发布到共享场景目录。原无频率标记的历史成品保留。
- 候选映射（按内部编号1–34顺序）：`[1 29 33 8 28 22 18 20 21 2 3 4 5 6 7 9 10 11 12 13 14 15 16 17 19 23 24 26 27 30 31 32 34 36]`。0仍为现有回退状态；内部27是200档冰球，内部34是 BrownFrancis6ColumnRosette。没有液态ID25，也没有把ID36冒标为37。
- 新冻结库及摘要：`data/habit_lut_arts34_v1.mat`、`data/habit_lut_arts34_v1.mat.json`；原九种直接复制本地旧频率库数值，其余25种来自[官方1.1.0 TOR数据](https://zenodo.org/records/4646605)，不外推缺失数据。使用同版 MATLAB 接口，原始数据/许可/下载校验记录保存在 `data/arts34_sources_v1/`。尺寸采用 NetCDF 的精确 ShapeData；仅对真实同Dmax质量变体沿用原有合并规则。温度190/230/270 K、线性频率插值、CH23使用165.5 GHz光学约定、g修正关闭均保持。
- 构建记录：`logs/arts34_native_plan_v1.json`、`logs/arts34_native_build_v1.json`。新内核分别为 `mex_matlab_mrt_P3ICE_MPH_CACHE_H34_V1`、`mex_matlab_mrt_P3ICE_MPH_ONLINE_H34_V1`、`mex_matlab_mrt_P3ICE_TBONLY_DD4_H34_V1`、`mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_V1`；参考路径也使用支持34种的新内核。生产仍使用本项目原有共享单粒子 Mie 工厂，查表身份不变；场景亮温及预处理身份包含新库/映射/构建清单/MEX校验值，禁止沿用九种亮温结果。
- 验证：冻结基线、九种40/200行三柱26通道兼容性、72层逐项选择、34种合成选择/质量归一化/覆盖率/并列/复查/回退、四内核逐一强制ID0–34及非法35、真实三柱26通道、缓存开关/HV共用/候选身份隔离及完整结果复用通过（启动默认/HV检查见 `tests/habit34_default_v1.json`，全通道S1/S3见 `tests/habit34_controls_v1.json`）。没有恢复暂停任务，没有新增断点机制。单柱89 GHz强制习性试验中查表/在线最大差0.048053 K，8/4 µm最大差0.046541 K；这不是整场误差上界，也不是扩库模型差异的验收门槛。
- 实测三柱：九种/34种总墙钟115.68/114.17秒，RT阶段39.19/41.08秒，均74次实际RT、26次缓存命中。按九种后34种顺序运行，共享表/文件缓存状态不同，不据此宣称扩库提速或推算整场用时。测试进程峰值RSS约5.64 GiB（包含两组主入口、加载的测试夹具及缓存，不代表单worker内存上界）。同网格72层匹配最小指标不劣于九种；诊断回退比例由40.28%变为22.22%，不据此声称观测精度改善。逐通道ΔTB、选择直方图、耗时及内存原始指标见 `tests/habit34_scene_v1.json`。
- **配置与运行**：仅运行本 Pro 主程序，在顶部“用户配置”修改参数。默认26通道、G16候选集合、fast8、8流＋8 µm、`mode='continue'`；当前脚本配置32 workers，推荐12。agent 执行超过12 workers或整场任务仍须按 AGENTS.md 单独确认。
  - `dataset`、`single_scene`、`run_mode`：选择场景；`run_mode` 支持 single/batch。当前 WRF/HDF 文件名固定为示例场景，换场景或批量自动选文件时需将 `wrf_filename`、`mwri_filename` 清空，或填写各场景实际适用的文件名。
  - `MWRI_frequency_channel=1:26`：CH1–8/11–18 使用原球形HG（phase_matrix=0），CH9–10/19–26 使用高频P3路径。
  - `selection_profile='fast8'`：初选8 µm、复查2 µm；validated 为2/0.5 µm。覆盖率、匹配门槛、并列及回退规则不变。此前的1 K是提速样本筛选目标，不是扩库模型变化的验收门槛或整场误差上界。
  - `habit_family='G16'`：MPH候选集合模式，支持G9/G16/G27/G34；G16为原九种加ARTS ID17/19/23/26/30/32/34，G27为原九种加十八种新增单晶，G34为全部34种。兼容旧测试值all，等同G34。`habit_count=34` 是底层LUT/MEX容量，日常保持不变；9仅用于旧内核回归。`physics_mode` 为 MPH/S1/S3，默认 MPH；未显式指定候选模式的S1/S3及旧九种内核控制测试沿用原all路径。
  - `rt_profile='tb_only_dd8'`：8 µm亮温专用内核；tb_only_dd4 为4 µm亮温专用内核；reference 为4 µm完整参考内核。34种模式均选择 H34_V1 内核。`rt_num_streams=8`；6/4属于近似试算，不作为当前推荐。`high_reference_online=true` 仅与 reference 配合使用。
  - `mex_function` 保留旧参考/共享Mie表身份；34种实际高频内核由 `rt_profile` 及构建清单选择。不同候选、LUT、MEX、流数及输入使用独立结果和亮温缓存身份；共享单粒子Mie表保留于本 Pro 的 `scratch/softmie_tables_v1/`。
  - `flag_parallel`、`num_workers`：控制进程并行；测试可设 `flag_parallel=0`。`CHUNK=0` 自动将整个通道作为一批；正整数改变批大小，不产生可恢复的逐块断点。
  - `fov_subset`、`line_subset`：留空计算整个场景，非空只计算指定像元。当前主入口没有 `flag_downsample`、`MAX_RT_PER_GROUP` 或预览保留数量选项。`capture_rt_fixture` 仅供不超过3个像元的测试，日常保持 false。
  - `mode='continue'` 且 `reuse_complete_result=true`：已有单文件的身份、掩码、有效亮温、习性映射及内嵌内容校验合格后直接复用，本次新增0 RT。存在旧格式、身份不匹配或损坏的同名文件时，在RT前报错并保留它；显式选择overwrite才会重算并原子替换该文件。没有跨进程的场景缓存或中断行/块续传，失败/中断后需重新计算；旧文件始终保留到新结果验证合格后才可被显式overwrite替换。
  - `retain_run_diagnostics=false`：默认将紧凑习性ID及来源嵌入最终MAT。true或兼容选项pin_result=true保留完整诊断，也仍在同一个MAT内，不另写冻结文件；当前没有场景缓存清理或预览淘汰，pin不承担这类清理保护作用。
  - **场景数据只在内存复用**：大气、PSD及选择按组复用；HV使用原有物理签名，在客户端汇总后供后续通道/worker读取，最多保留一个频率组。关闭use_tb_cache会关闭HV复用，但不会恢复磁盘缓存。主入口不再调用p3_scene_store，不创建scene_work、scene_inputs、scene_checkpoints、场景index.json、独立freeze或md5文件。共享 `scratch/softmie_tables_v1/`、粒子LUT、全球盐度及既有缓存/结果均不删除。
  - `flag_save=1` 才保存最终MAT；`flag_imaging=1`仅显示图，不再另存PNG；`flag_beam_convolve=1`开启卷积。孤立像元/稀疏子集测试通常关闭卷积。flag_save_diag目前仅支持0，原生临时诊断放在本次独立scratch/内存盘，运行结束只清理这些少量临时文件，不进行场景缓存大扫除。
  - `keep_worker_pool=false`：默认结束后关闭本次并行池；true可供测试保留匹配身份的池。`native_diag_memory=true` 仅将小型原生诊断写内存盘，不迁移共享Mie表。

### 历史九习性 RT 提速实测（2026-10-19）

下表保留原九习性版本的测量结果，不代表34习性整场性能或误差上界。

- **V2 RT 候选实测（2026-10-19）**：`physics_mode='MPH'`，三个真实海面代表柱、60 层、26 通道、74 组实际射线；按实际 H/V 极化及边带均值计算通道 ΔTB。亮温缓存关闭，逐射线配对、预热后重复两次，统计每组中位耗时之和；不包括预处理、FASTEM、磁盘 Mie 表载入、卷积和结果写盘。每项加速均相对同轮原版 8 流/4 µm，不乘算加速倍数，不据此推算整场用时。

| 候选 | 流数 / 高频光学积分 | MEX 实测加速 | 最大通道 ΔTB | 95% 分位 |
| --- | --- | --- | --- | --- |
| 亮温专用（第一轮） | 8 / 4 µm | 1.04 倍 | 0 K | 0 K |
| 亮温专用＋减流（第二轮） | 6 / 4 µm | 1.03 倍 | 10.47885 K | 9.12161 K |
| 亮温专用＋减流（第二轮） | 4 / 4 µm | 1.01 倍 | 13.53476 K | 11.48378 K |
| 亮温专用＋粗积分（第三轮） | 8 / 8 µm | 1.96 倍 | 0.063253 K | 0.019050 K |
| 亮温专用＋粗积分＋减流（第三轮） | 6 / 8 µm | 2.09 倍 | 10.47885 K | 9.12161 K |
| 亮温专用＋粗积分＋减流（第三轮） | 4 / 8 µm | 2.08 倍 | 13.53476 K | 11.48378 K |

单独跳过 RT 灵敏度求解、Jacobian 后处理和多输出拷贝，在三轮中测得约 1.01–1.06 倍；仍有原有光学及其导数准备，不能把它当作数倍加速。减流独立收益不明显，且最大差出现在低频通道（6 流 CH6、4 流 CH1），不建议采用。8 流/8 µm 的最大通道差出现在 CH26；高频 MPH 单独约 1.97 倍，低频 HG 数值不变。用户已批准默认使用 `rt_profile='tb_only_dd8'`、`rt_num_streams=8`；未启动整场，也未把该样本误差当作整场上界或观测精度结论。完整逐通道和分路径证据见 [RT 汇总](results/rt_optimization_summary_tp7ed8c88b_4866_4535_a35f_eb8d24546aa6.json)，冻结容差和既有批准边界不变。

### 通用场景输入

- **输入目录**：日常仍只运行同一个主程序。默认从 `scene_root/dataset/single_scene/` 读取，`scene_root` 默认是 FY3G 根目录 `data/`（不是 Pro 项目内的 `data/`）。`run_mode='batch'` 扫描匹配场景名的目录，不再限定 2024 年；遇到不兼容或歧义输入时明确报错，不静默选文件。
  - 场景名格式 `YYYYMMDD_HHMM_firsttolast`；沿用原程序 `(first,last]` 扫描线约定，即 MATLAB `first+1:last`。例如 `1150to1250` 是 100 行，`1200to1400` 是 200 行；切片必须在 HDF 范围内。
  - `wrf_filename=''` 自动选择唯一兼容的 WRF P3 文件；常规 WRF 与 P3 并存时按 `QNICE/QIR/QIB` 识别。多个兼容文件必须显式指定，不按文件顺序或最近时刻猜选。`mwri_filename=''` 要求唯一 FY3G HDF，多文件时同样显式指定。文件名选项可以使用场景内相对路径或绝对路径。
  - WRF 必须包含 `P/PB/PH/PHB/T/QVAPOR/QCLOUD/QRAIN/QICE/QNICE/QIR/QIB/XLAT/XLONG/TSK/U10/V10/LANDMASK/Times`，59 个质量层与 60 个交错高度层，且只有一个时间记录；DOTLRT 仍固定为 60 层。实际 WRF 时间与 S1/S2 扫描时间来自文件，结果中记录来源和时间差；不自动进行时间插值。
  - `wrf_txt_dir=''` 时优先查找场景内 `wrf_txt/` 或场景根目录中与 WRF `Times` 对应的 `modelTemperature<时间>.txt`、`modelRHumidity<时间>.txt` 配对文件，按实际水平网格大小加载。没有 TXT 时直接从 WRF 位温、气压和水汽计算 TK/RH，采用 [NCAR DCOMPUTETK/DCOMPUTERH](https://github.com/NCAR/wrf-python/blob/develop/fortran/wrf_user.f90) 及其常数；无需安装 NCL。显式指定 TXT 目录但文件缺失或形状不符时拒绝运行，不静默回退。
  - FASTEM 海面配置不变。默认盐度使用本 Pro 的 `data/SSS_global_0.5.mat`，与原球形方案所用文件逐字节相同（MD5 `9ba84c70efddecd93787768bd60d8613`），是静态二维全球场，不按月份切换。完全沿用 `salinity_calc` 的 `linspace(-180,180)` / `linspace(-90,90)` 网格、`interp2(...,'spline')` 和负值截零规则，按 S1/S2 各自经纬度取值；不需要另外为每个场景准备盐度。`salinity_file` 可显式覆盖，场景内存在 `sea_salinity.mat` 时也可使用该输入；支持含 `SSS` 的原球形格式、标量 `salinity` 或同尺寸 `Lat/Long/salinity` 网格（PSU）。`sea_salinity=[]` 表示使用盐度场，只有显式数值才使用常量。旧场景的冻结逐像元盐度不改，盐度源文件校验值加入新场景缓存身份。
  - `scene_input_mode='auto'` 仅对默认路径、默认输入设置的 `20240113_1844_1150to1250` 保留冻结兼容路径；其余场景使用通用输入。`'generic'` 强制通用路径。显式更换输入文件、TXT 或盐度配置也使用通用路径。
  - 当前日常入口显式以空缓存根目录调用 `p3_scene_atmosphere`，只返回内存中的S2大气；S1同样在内存构建。大气、PSD及习性数据不写场景目录。历史scene_work/scene_inputs目录属于旧版本资产，仍保留，但新入口不再添加文件。通用场景仍使用本Pro的全球盐度及只读WRF/HDF输入。

### 结果、缓存与验证边界
- **单文件结构**：主结果保留TbMap、TbMap_raw、TbMap_sb、有效掩码、经纬度、观测、beam_meta和辅助统计等变量，增加内嵌freeze。`meta_out.storage_layout=single_mat_memory_v1`，payload_md5校验内容。先验证无失败RT、保存临时MAT并读回校验，合格后才原子发布；临时文件正常退出/失败时移除，最终目录不留旁路校验或索引文件。完整结果复用不依赖工作缓存或独立冻结记录。
- **场景之间隔离**：正式文件位于各自的输入场景目录，输入/代码/LUT/MEX/配置身份写入文件；切换场景重建内存数据，共享查找表可继续使用。同一运行按组保留预处理，HV仅保留当前频率组，避免内存随26通道无限增长；整场峰值内存尚未实测。历史索引和断点保留，不自动接管或删除。

- **成功后的产物**：每场景仅一个最终亮温MAT。成功后没有新场景磁盘缓存需要清理；失败时不发布新最终结果，重跑重新计算。共享Mie表可能按物理频率需要补充，这是跨场景可复用资产。旧缓存/旧结果、本轮测试输入及报告不在自动删除范围内。

- **绘图**：主程序内嵌 `plot_channel_MPH`（复刻原程序三面板风格）；需重新出图时设置 `flag_imaging=1`、`reuse_complete_result=false`，再运行对应通道，避免直接返回已完成结果而跳过绘图。
- **整场与h验证**：ARTS34归因实验只运行三柱26通道；随后已对用户提供的上述完整场景Pro/Plus既有结果完成26通道h后处理，未由agent启动整场RT。尚未完成独立多场景验证。历史对照驱动不是当前ARTS34整场验收证据；使用前需核对其候选集合、输入参数及输出路径，并取得整场/恢复计算的明确授权。日常运行仍只有本 Pro 主程序，不自动执行历史整场或监督命令。

- **环境**：MATLAB R2022b（`/home/public/MATLAB/R2022b`）、Parallel Computing Toolbox（进程池）、Mapping Toolbox（`load coastlines`）、gfortran（mex 编译用，已编译 mex 直接可用）。

## 5. 代码说明（目录树）

```
DOTLRT_P3ICE_Pro/
├── README.md, manifest.csv（历史）、manifest_source_retirement_20261019.csv 及 .md5（保留静态快照；其余根目录历史 manifest_ 清单已备份到工作区外，见 §2）
├── DOTLRT_FY3G_MWRI_Main_Ver8.m  日常唯一主入口，顶部配置后直接运行
├── p3_resource_policy.m                     主脚本自动使用的资源设置（推荐 12、上限 32）
├── archive/retired_entrypoints_20261018T112057Z/  旧主程序与封装原样归档，主目录不再保留
├── functions/                               本项目自有 MATLAB 模块
│   ├── p3_wrf_to_pixels.m                   WRF→像元大气剖面（P/PB/PH/PHB/qvars 走 netCDF；T/RH 走 NCL txt 缓存 data/wrf_txt/）
│   ├── P3_PSD_reconstruct.m                 P3 双矩 PSD 重建（μ/λ/n0，输入 tab 见 data/）
│   ├── p3_seg4_select_col.m / _layer.m      v2 逐层 seg4 habit 选择（冻结阈值/并列/回退；0 行守卫）
│   ├── p3_selection_policy.m                validated/fast8 选择网格及试算标签（物理门槛不变）
│   ├── p3_tb_product.m                      单个最终MAT的原子发布/内容校验/完整复用
│   ├── p3_scene_store.m / p3_scene_workspace.m  场景索引、结果复用、工作缓存归属与成功后清理
│   ├── p3_compact_freeze.m                  保留实际习性编号及来源，精简重复诊断
│   ├── p3_scene_descriptor.m / p3_scene_observation.m  通用场景文件选择、P3/层数检查、扫描时间
│   ├── p3_scene_wrf_pixels.m / p3_scene_atmosphere.m / p3_scene_salinity.m  通用输入及独立缓存
│   ├── p3_mph_worker_init.m                 parpool worker 初始化（独立 cwd 隔离 diag 写入）
│   ├── p3_channel_routes.m / p3_finalize_channel.m  通道白名单、统一卷积/掩码/辅助统计
│   └── p3_hash_value.m / p3_file_md5.m / p3_save_atomic.m / p3_checkpoint.m / p3_finalize_selection.m  内容标识、原子保存、历史断点辅助与最终选择表（当前入口不调用断点写入）
├── functions/vendor/                        生产侧原样收录（不改动）：DOTLRT_atmosphere_inputs.m、WRFdata_quality_control.m、calcemis.m、fastem_6.m、DOTLRT_MWRI_beam_convolve.m、DOTLRT_to_FY3G_MWRI_TB.m、FY3G_MWRI_to_DOTLRT_channel_index.m
├── src/                                     冻结旧数值源码；H34源码派生到独立scratch，位置见构建清单
├── mex/                                     H34_V1四个新内核、低频HG、L3哨兵、FASTEM及旧参考MEX
├── data/                                    运行必需数据
│   ├── habit_lut_arts34_v1.mat(.json)         当前34习性库（JSON实际名为 .mat.json）
│   ├── habit_lut_L4.mat / habit_lut_p2.mat / habit_selection_map_L3.mat(.txt)  旧九种参考/L3哨兵/冻结规则
│   ├── obschain_cache_v1.mat(.md5) / p3_psd_branch_audit.mat / p3_seg4_freeze_v2.mat(.md5)
│   ├── fastem_5.mat / level2_build_cmds.txt / level4_baseline.md5 / region_baseline_v1.manifest
│   ├── SSS_global_0.5.mat                    与原球形方案相同的全球盐度场，通用场景默认使用
│   ├── scene_work/<场景>/<方案>/<身份>/       旧版场景工作缓存；新主入口不再新增，不逐块续传
│   ├── abcd_inputs.mat                      旧示例场景S2大气
│   └── wrf_txt/modelTemperature|modelRHumidity_*.txt  旧示例场景T/RH输入
├── results/                                 旧参考产物保留；新子集结果进入subsets，正式文件只保存在输入场景目录
├── tests/
│   ├── test_memory_output.m                 单文件/失败保护、真实26通道、跨worker复用、换场景验证
│   ├── test_habit34_*.m / habit34_*_v1.json   当前扩库兼容性、边界、主入口及控制路径证据
│   ├── build_habit34_lut.m / build_habit34_mex.m  新库/内核构建（需授权，拒绝覆盖）
│   ├── p3_test_scene.m / legacy_entrypoints.json  仅供测试与对照驱动访问归档版本；日常无需调用
│   ├── test_entry_consolidation.m / test_entry_cleanup_paths.py  单入口迁移与归档完整性检查
│   ├── test_scene_store.m / test_scene_store_integration.m  历史合成保留/清理及旧版续算测试（不代表当前入口支持续传）
│   ├── test_generic_scene.m / generic_scene_fixture.m  合成P3/HDF、多日期短切片、26通道及输入拒绝检查
│   ├── test_scene_global_salinity.m          对原球形盐度函数逐位比较，并核对冻结 S2 盐度
│   ├── test_scene_lifecycle*.m               历史生命周期/续算测试；当前入口保留缓存且不逐块续传
│   ├── run_baseline_check.m                 整合自检：hash 断言 + 165.5V 中心 L3 基线复现 + MPH 全回退逐位（2+2 RT）
│   ├── p3_mph_unittest.m                    MPH mex 接口 A–E 逐位单元测试（5 RT）
│   └── p3_mph_bench.m                       串行/4/8/12 worker 短基准（60 柱）
├── logs/、scratch/                          运行/编译记录（成功 run 清理自己的 scratch，编译快照保留）
```

历史开发脚本及中间产物的归档来源见§2；历史归档成员名不代表当前同名保留项目的可访问路径，不加入生产运行依赖。

## 6. 接口与版本（当前实际使用，勿混用旧阶段 hash）

### 当前ARTS34资产

| 用途 | 文件 | MD5 |
| --- | --- | --- |
| reference | mex/mex_matlab_mrt_P3ICE_MPH_CACHE_H34_V1.mexa64 | ff624b30dd5ef7709d910bbdad9a8895 |
| online | mex/mex_matlab_mrt_P3ICE_MPH_ONLINE_H34_V1.mexa64 | eb7959966c79e3e89bebc42c632c40d4 |
| tb_only_dd4 | mex/mex_matlab_mrt_P3ICE_TBONLY_DD4_H34_V1.mexa64 | 18fabc61140828ee56b21f635bafa008 |
| tb_only_dd8 | mex/mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_V1.mexa64 | 296bb31edd1d2d9cf274658640e88c70 |
| 34习性完整频率库 | data/habit_lut_arts34_v1.mat | 685fa22f3b88571a8ed0c759b4327cba |

生产侧先按频率切成 `LUT(200×47×34)`、`GC(200×15×34)`，再通过18输入接口调用H34内核；3温度×3光学量的9列布局保持不变。默认TBONLY_DD8只返回一个输出 `[H V]`；完整参考/在线内核保留8输出，Jacobian尚不作为已验证能力。调用及参数打包以 `functions/p3_rt_native.m` 为准。新库/构建摘要记录来源和校验值，旧库及冻结代码不覆盖。

### 旧九习性及哨兵参考资产（保留）

| 对象 | 文件 | md5 |
|---|---|---|
| 旧 MPH LUT mex（严格回归失败，主程序拒绝使用） | mex/mex_matlab_mrt_P3ICE_MPH_LUT.mexa64 | 68ab023e6ce0b72de88f221e59d332cc |
| MPH 在线参考 mex（独立参考，保留） | mex/mex_matlab_mrt_P3ICE_MPH.mexa64 | f4800b243020d82d62de8a5ed6f9892b |
| V4 加速 mex（保留的 2 µm 参考，严格验收通过） | mex/mex_matlab_mrt_P3ICE_MPH_LUT_V4.mexa64 | d97bdacb5682584265a0c7202167f5e2 |
| FAST_DD4_V1（保留的 4 µm 参考，用户批准） | mex/mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1.mexa64 | 050ac71048c1477e953128ede6602388 |
| FAST_CACHE_V1（旧九种参考/当前共享Mie表身份，4 µm） | mex/mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1.mexa64 | 6c9ad939084539bb20d25235f5cf5b79 |
| 低频球形 HG（原项目二进制副本） | mex/mex_matlab_mrt_spherical_HG_reference.mexa64 | 1fad96182e2002a336165dc61a80f835 |
| 高频精确在线 4 µm（新增频率回退/参考） | mex/mex_matlab_mrt_P3ICE_MPH_DD4_ONLINE_V1.mexa64 | 19877d82db6c3899f631fd324b5eb52e |
| 高频扩展光学表 | data/habit_lut_allfreq_v1.mat | 55923606eaaec850926ec1beb6876373 |
| L3 生产 mex（哨兵用） | mex/mex_matlab_mrt_P3ICE_L3.mexa64 | 51d8ab51513c7235228b602b93445be0 |
| FASTEM-6 mex | mex/mex_matlab_fastem6.mexa64 | 815cc5e04b1dba331889e037c1a61c9f |
| habit LUT（旧9 habit参考） | data/habit_lut_L4.mat | fd774eeada333714ac32a8bdc137c43a |
| habit LUT（L3 哨兵用） | data/habit_lut_p2.mat | 70d0236805d6a83d94fd881a9f6c93a3 |
| seg4 筛选冻结 v2（规则/hash 引用） | data/p3_seg4_freeze_v2.mat | 60116476458e773b7b0faab123417a3f |

- 历史九习性完整参考调用（非当前默认TBONLY输出接口）：`mex_matlab_mrt_P3ICE_MPH(orbit, zen, 1, [freq 0 0 200 0.05], nstr=8, nsang=9, surf(9×3), nz=60, atm(60×9), scf=0, 1, p3in(60×5), 1, LUT9(40×47×9), GC9, [1 0 0 1], sel_map(4×11), seg4_id(60×1))`；输出 o{1}=[H V]（V 取 o{1}(2)），o{2}=τ，o{3}=分层 TB。l3f=[sel gf ens mph]；mph 模式要求 habit_flag=1、sel=1、ens=0；频率验证 [89,190.31]。
- 参数维度/单位：p3in 列 = μ[–], λ[m⁻¹], n0·ρ_dry[m⁻⁴], Frime[–], rho_rime[kg m⁻³]；大气 atm 60×9 与 L3 同布局；surf 行=[入射角°, Rv, Rh]。
- **构建**：当前H34内核使用 `tests/prepare_habit34_mex.py` 准备独立源码，再以 `tests/build_habit34_mex.m` 构建；记录见 `logs/arts34_native_plan_v1.json` 与 `logs/arts34_native_build_v1.json`。新库构建见 `tests/build_habit34_lut.m`。现有v1资产受拒绝覆盖保护；重新构建须先按AGENTS.md授权、使用新的版本/文件名，不直接在冻结src内编译或覆盖既有产物。

## 7. 历史阶段完成记录（当前Pro结论见§2）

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
- **足迹/波束卷积**：主程序默认开启 `DOTLRT_MWRI_beam_convolve`；ARTS34三柱验证关闭卷积，未验证整场卷积后的精度。稀疏子集不宜当作完整卷积场；历史降采样预览另属旧版本证据。
- **时间/位置差异（旧示例场景）**：文件名 18:44 为观测轨道文件起始时刻；实际切片约 19:16–19:19 UTC，WRF 为 18:30 UTC（差约 47–50 min），是未排除的混杂因素；不把平均 O-B 减小当作"物理更正确"的单独证据。
- **软球介电来源核实（2026-10-17）**：实际调用 `hydro_master_derivatives.f90:h2o_ice_diel_d`，该实现为 Warren 表及 Hill 插值，声明温度范围 193.15–273.15 K；不是部分旧注释所称的 Mätzler 模型。ARTS 数据的介电来源与其不同，这是后续物理评价需区分的限制。本轮不改变原介电模型。
- **Jacobian**：mex 有 dTb 输出槽（o{4:7}），但 MPH 路径未验证，不视为可用。
- **候选数据库**：Pro当前已扩为34种纯冰候选，保留旧九种数值并追加25种，冰球完整200档。三柱26通道中相对九种最大亮温变化29.931917 K（CH9），属于模型变化，不代表精度改善。旧九种的覆盖率/回退样本只用于历史追溯，不能外推为34种的整场覆盖结论。
- **并行与性能现状**：当前ARTS34数值验证实际串行，LUT构建使用8 workers；生产配置仍为32 workers，推荐12，agent超过12需确认。历史4/8/12逐位或断点续算记录不等于现有ARTS34整场验证。实测范围及耗时见§4，每次RT临时诊断仍存在。
- 已完成§2所列用户提供单场景完整结果的Pro/Plus h比较；多独立个例的h精度比较仍未完成。历史暂停任务保持暂停；既有结果后处理及修复/小样本授权不等于启动整场或恢复暂停计算的授权，须另行取得用户明确指令。

## 9. 当前验证证据与历史产物

当前单文件存储验证及报告路径见 `logs/memory_output_handoff_v1.json`，测试入口为 `tests/test_memory_output.m`；旧版本基于场景索引/磁盘缓存的集成报告保留，不代表新格式要求这些文件。

ARTS34扩库时的历史证据为 `tests/habit34_scene_v1.json`（三柱26通道及缓存/完整结果复用）、`tests/habit34_controls_v1.json`（S1/S3全通道对照）、`tests/habit34_default_v1.json`（启动默认与HV共用）及 `logs/arts34_handoff_v1.json`。本轮只完成有限样本，尚无由这些测试得出的ARTS34整场或观测h精度结论。

以下为旧版本历史产物索引；旧名称“已移除/已退役”仅描述当时的源项目，不指当前同名的独立保留项目：

本目录 `results/` 保留软球回归参考及 2026-10-17 新增的冻结/测试产物；本轮完整场景与分布验证的实时状态、日志和结果索引以 §2 及 validation_study_status_*.json 为准。历史有效场景结果仍在以下两处（不覆盖）：

- **已退役源项目的归档**：§2 独立备份中的 `DOTLRT_P3ICE.tar.gz` → 成员目录 `DOTLRT_P3ICE/results/`（历史记录为 44 个文件，实际备份逐项见归档清单）；原工作区目录已移除——
  - 整场景预览（2026-10-16，规则降采样 920 RT+3 哨兵，全幅均匀抽稀）：`DOTLRT_TB_3km_MPH_20240113_1844_1150to1250_1150to1250.mat` + `MPH_20240113_1844_1150to1250_CH{9,23,26}.png`。有效像元掩码 valid_mask 在 .mat 内；89V Bias −1.58/RMSE 10.96、165.5V −2.98/22.59（全幅网格含晴空海面，勿与雪带区域 O-B 直接比较）；ch26 无通道合成值。
  - 区域基线/对照（最小区域 210 柱，冻结口径）：`p3_region_run.csv`（S3 基线）、`p3_region_cfg.csv/.mat+图`（S0/S1/S2/S3/F 对照）、`p3_region_stats_corrected.csv`（更正后冷区统计）、`p3_mph_region_run.csv` 等 MPH 区域包结果、`p3_mph_covcheck.csv`（光学/质量覆盖分离）。
  - 冻结记录：`p3_main_mph_freeze.mat+.md5`（预览 run）、`p3_mph_region_freeze.mat+.md5`（区域选择）；v2 规则在 `data/p3_seg4_freeze_v2.mat+.md5`。
- **代码打包快照**：`/home/heym/project/FY3G/DOTLRT_P3ICE_code.tar.gz`（打包于精简前，内含上述 results/ 全部文件与当时版本的 README）。
- 未解决的统计冲突：无未决冲突；注意"暖区数字"曾与"冷区数字"口径混淆（已更正，见 §7）。

## 10. 修复队列与已实施优化（完整证据在 logs/ 与 results/ 报告 JSON）

以下日期条目为历史修复记录；其中的默认内核、续算及阶段验收状态以当时版本为准。当前Pro配置和限制见§2、§4、§8，不据此启动历史任务。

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

1. 按工作区AGENTS.md只读本README相关节。仅核心数值路径/MEX/接口修改先跑冻结基线；文档修改只做文本、格式与路径检查，不运行数值计算。
2. 当前活跃项目为本 Pro；`../DOTLRT_P3ICE/` 与 `../DOTLRT_P3ICE_Plus/` 为独立保留项目，不进入、读取或修改，不借用代码/缓存/结果。§2旧名称的退役记录仅是历史事件，不改变当前工作区访问边界。公共WRF/HDF只读。
3. 不覆盖基线产物与冻结文件（mex/LUT/映射/结果/断点）；新结果用新文件名或记录版本。
4. 不按 O-B 自动调 habit、阈值、权重；选择规则/物理/数值精度改动必须先逐位回归（tests/ 现有检查+目标断言），不得事后放宽容差。
5. 不把计划写成已完成；正在运行/未完成状态如实记录于 §2。
6. 普通任务更新本 README 相应章节，不再每轮新建 MD。
7. 输出以可运行代码与实际图片为主；项目无 LICENSE 文件——源码系内部 DOTLRT 衍生（含 ARTS habit LUT 数据），对外分发/授权状态未明，打包分发前需另行确认。
