"""Publish only after bounded speed123 numerical proofs have passed."""
import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

root = Path(__file__).resolve().parents[1]


def read(name):
    return json.loads((root / name).read_text())


def digest(path):
    return hashlib.md5(path.read_bytes()).hexdigest()


def main():
    names = {name: f"results/speed123_{name}_v1.json" for name in
             ("native", "warm", "variants", "cache", "scene")}
    proofs = {name: read(path) for name, path in names.items()}
    assert all(p["passed"] for p in proofs.values())
    n, w, v, c, s = (proofs[k] for k in ("native", "warm", "variants", "cache", "scene"))
    assert n["n_cases"] == 36 and v["n_cases"] == 24 and w["n_cases"] == 14
    assert n["all_eight_outputs_bitwise"] and v["all_eight_outputs_bitwise"] and w["HV_bitwise"]
    assert c["max_delta_K"] == 0 and s["cache_on_off_max_delta_K"] == 0
    assert s["zero_RT_checkpoint_replay"] and s["online_reference_max_delta_K"] <= .2
    assert s["cached_calls"] < s["uncached_calls"]
    target = root / "results/speed123_adoption_v1.json"
    assert not target.exists(), "Never overwrite a published proof"
    report = dict(status="validated_and_adopted_production_paused",
                  completed_utc=datetime.now(timezone.utc).isoformat(),
                  entry="run_p3_scene", backend="mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1",
                  backend_md5=n["mex_md5"], reports=names,
                  report_md5={k: digest(root / p) for k, p in names.items()},
                  policy=s["policy"], exact_native_cases_all_8_outputs=60,
                  additional_frequency_HV_cases=14, scene=s,
                  scene_scope=dict(MPH_channels=list(range(1, 27)),
                                   S1_S3_channels=[1, 2, 9, 10, 26], columns=3),
                  scene_stage_files=read("logs/speed123_scene_resume_20261017.json"),
                  maximum_workers=12, maximum_simultaneous_test_workers=10,
                  production_remains_paused=True, full_scene_h_verified=False,
                  limitations=["Finite columns are not a scene error bound",
                               "Cache reuses brightness only; no Jacobian claim",
                               "Cold table construction is still required once per exact frequency/binary",
                               "Trial stage times are not a full-scene speed estimate"])
    target.write_text(json.dumps(report, ensure_ascii=False, indent=2))

    # Preserve explicit older backend routing and all original numerical files.
    (root / "run_p3_scene.m").write_text("""function result=run_p3_scene(config)
% Default mixed 26-channel entry with verified speed123 optimizations.
modern={'mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1','mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1'};
if isfield(config,'mex_function')&&~ismember(config.mex_function,modern)
    result=run_p3_scene_fast(config);
else
    result=run_p3_scene_all(config);
end
end
""")
    wrapper = root / "run_p3_scene_all.m"
    text = wrapper.read_text()
    marker = "% All 26 channels: original spherical HG below 89 GHz; P3 MPH at/above 89 GHz.\n"
    assert marker in text
    backup = root / "archive/before_speed123_20261017/run_p3_scene_all.m"
    assert not backup.exists()
    shutil.copy2(wrapper, backup)
    text = text.replace(marker, marker + """if ~isfield(config,'mex_function')||strcmp(config.mex_function,'mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1')
    result=run_p3_scene_speed123(config);return;
end
""", 1)
    wrapper.write_text(text)

    p = root / "README.md"
    text = p.read_text()
    text = text.replace("`run_p3_scene` 默认进入 `DOTLRT_FY3G_MWRI_Main_Ver8_batch_all_channels.m` / `run_p3_scene_all`",
                        "`run_p3_scene` 默认进入新 `DOTLRT_FY3G_MWRI_Main_Ver8_batch_speed123.m` / `run_p3_scene_speed123`；原全通道入口保留")
    start = text.index("- **当前默认入口**")
    end = text.index("\n", start)
    text = text[:start] + ("- **当前默认入口**：`run_p3_scene(config)` → 全 26 通道 speed123 主程序。"
        "低频仍为原球形 HG（phase_matrix=0）；高频为批准的 4 µm + FAST_CACHE_V1。"
        "同输入 H/V 与有效习性相同方案复用亮温，Mie 表按原始频率与二进制身份持久保存。"
        "176.31/190.31 GHz 经用户批准使用查表（仅这两个频率 max=0.2 K / median=0.012 K），"
        "原冻结参考容差不改。显式旧 MEX 仍进入历史入口。汇总 `results/speed123_adoption_v1.json`；整场暂停。") + text[end:]
    text = text.replace("FAST_DD4_V1（当前默认，4 µm，用户批准且合并验收通过）",
                        "FAST_DD4_V1（保留的 4 µm 参考，用户批准）")
    marker = "| 低频球形 HG（原项目二进制副本）"
    text = text.replace(marker, f"| FAST_CACHE_V1（当前默认，4 µm，精确磁盘表缓存） | mex/mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1.mexa64 | {n['mex_md5']} |\n" + marker, 1)
    old = "176.31/190.31 GHz 的查表中位误差分别为 0.0113934/0.0117091 K，大于原 0.01 K，默认保留在线计算，未放宽容差。"
    assert old in text
    text = text.replace(old, "176.31/190.31 GHz 原因中位误差 0.0113934/0.0117091 K 超过 0.01 K 而回退在线；"
        "现按用户批准改用查表，仅这两个频率采用 max=0.2 K / median=0.012 K；旧参考容差及旧入口不改。")
    text = text.replace("python3 tests/run_validation_study.py mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1 --workers 12",
                        "python3 tests/run_validation_study.py mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1 --workers 12")
    text = text.replace("标签 `approved_dd4_h_validation_v1`", "标签 `speed123_h_validation_v1`，旧入口仍可复现")
    marker = "## 11. AI 接手约束"
    extra = ("**speed123 三项优化（用户批准，已验证并设为默认）**：新主程序/内核保持旧版本；"
        "H/V 与跨方案只复用完整物理输入相同的 H/V 亮温，不复用 Jacobian 或诊断。"
        "Mie 表以二进制 MD5 和原始频率位模式隔离，使用进程锁、完整性校验与原子发布；"
        "文件在 `scratch/softmie_tables_v1/`，每频率约 490 MB；亮温缓存分片存于 `scratch/tb_cache_speed123_v1/`。"
        "`use_tb_cache=false` 可关闭亮温复用以作同输入核对；`mode=overwrite` 重建断点时仍可命中物理缓存。"
        "60 组 H/V 的全部 8 输出及额外 14 频率 H/V 相对旧内核逐位一致；"
        "三方案缓存开关逐位一致（MPH 为 26 通道；S1/S3 各为 CH1/2/9/10/26 五通道）。"
        f"三像元全通道 RT 调用 {s['uncached_calls']}→{s['cached_calls']}，复用 {s['cache_hits']} 次，重放 0 RT；"
        f"相对已有在线 4 µm 三像元参考最大亮温差 {s['online_reference_max_delta_K']:.9g} K。"
        "这些是有限样本数值/工程检查，不构成整场误差上界或全场 h 结论。"
        "176.31/190.31 GHz 原查表样本最大误差 0.0684734/0.0701791 K；放宽范围见 §2/§8。"
        "整场驱动已支持新内核、使用独立 speed123 状态文件；仍仅选 CH23+CH9，未经恢复指令不运行。"
        "证据 `results/speed123_adoption_v1.json`；上限 12 workers，旧整场/监督组保持暂停。\n\n")
    assert marker in text
    text = text.replace(marker, extra + marker, 1)
    p.write_text(text)

    p = root / "logs/optimization_handoff_20261017.json"
    shutil.copy2(p, root / "archive/before_speed123_20261017/optimization_handoff_20261017.json")
    handoff = json.loads(p.read_text())
    handoff.update(backend=report["backend"], backend_md5=report["backend_md5"],
                   implementation="DOTLRT_FY3G_MWRI_Main_Ver8_batch_speed123.m",
                   speed123_report="results/speed123_adoption_v1.json",
                   speed123_policy=s["policy"], new_frequency_online_fallback_GHz=[],
                   validation_command="python3 tests/run_validation_study.py mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1 --workers 12",
                   status="production_remains_paused")
    p.write_text(json.dumps(handoff, ensure_ascii=False, indent=2))
    p = root / "logs/speed123_work_current.json"
    state = json.loads(p.read_text())
    state.update(status="validated_adopted_production_paused", public_default_unchanged=False,
                 report="results/speed123_adoption_v1.json", native_workers=0,
                 active_test_workers_max=0, test_matlab_pids=[])
    p.write_text(json.dumps(state, indent=2))
    print("SPEED123_ADOPTION_PASS numerical proofs passed; default published; production paused")


if __name__ == "__main__":
    main()
