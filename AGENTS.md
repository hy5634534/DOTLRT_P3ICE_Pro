# DOTLRT_P3ICE_Pro 工作约束

继承父目录 `../AGENTS.md` 的冻结、暂停、审批和输出规则；本目录为 `../DOTLRT_P3ICE_Plus` 的独立拷贝，是用户明确指定的后续优化目标（三个项目完全独立，改动其中一个不影响其他项目的运行和结果）。父规则中 Integrated 的节选读取、验证流程和原数值验收容差同样用于本目录，不因复制而解除物理/资产保护。

- `../DOTLRT_P3ICE/`（原 Integrated）与 `../DOTLRT_P3ICE_Plus/`（原 V2）是独立保留的项目，不修改、不写入、不借用其代码、缓存、断点或结果。参考结果读取本目录内已核验的副本。
- 日常仅运行本目录 `DOTLRT_FY3G_MWRI_Main_Ver8.m`，与 `../DOTLRT_P3ICE`、`../DOTLRT_P3ICE_Plus` 使用不同 MATLAB 进程；不要在同一会话混用同名函数、MEX 和单实例并行池。
- 全部新增结果、预处理、断点、Mie 缓存和编译产物必须在本目录内；新二进制使用新名字，禁止覆盖继承的 MEX/LUT/历史结果。
- 场景输出使用 `DOTLRT_TB_<date>_MPH_<候选模式>.mat`（G9/G16/G27/G34），与保留项目的 `_MPH.mat` 区分；内部结果同样按候选模式标记。少量像元测试不发布到公共场景目录，既有结果不覆盖。
- 现阶段保留原数值方案：60 层、海面配置、低于 89 GHz 球形 HG，其余 MPH。后续精度近似必须独立测量相对基准的 ΔTB，禁止按 OMB 调参。
- 复制来的历史状态 JSON/暂停 PID/绝对路径仅是来源记录；不得据此恢复原任务，也不代表本目录已执行历史整场。旧记录不重写；测试经 `tests/private/p3_clone_reference.m` 映射到本地参考副本。
- 公共 MATLAB 安装和 `../data/` 中 WRF/HDF 仍为外部只读输入；本目录的 LUT、全球盐度、代码、MEX、缓存和结果都是独立文件副本。
- 默认验证最多 12 workers，禁止启动整场或编译 MEX，除非用户另行明确授权。
- git 使用约定：每轮改动前/后提交一次，message 说明改动；实验走分支（如 `opt/arts34`），验收通过合并并打 tag（如 `v1.0`）。回退：`git log` 定位后 `git checkout <commit> -- <文件>` 或 `git revert <commit>`；整库回退 `git reset --hard <tag>`（先确认无未提交改动）。三个项目各为独立仓库，互不影响。
