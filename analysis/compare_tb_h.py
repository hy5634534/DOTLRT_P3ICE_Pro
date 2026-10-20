"""Compare completed, co-configured P3 scene runs by histogram fit h.

Kim et al. (2024), Eq.17; base-10 convention confirmed in Geer & Baordo
(2014), Fig.5: https://amt.copernicus.org/articles/7/1839/2014/
Bins: [0,400] K, 1 K wide. Zero counts replaced by 0.1; denominator is
the number of bins populated by observations BEFORE replacement. Numerator
includes simulated-only bins. All models use the same valid sample set.
"""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

EDGES = np.arange(401, dtype=float)


def histfit(obs, sim):
    obs, sim = np.asarray(obs).ravel(), np.asarray(sim).ravel()
    if not len(obs) or len(obs) != len(sim):
        raise ValueError("Need nonempty, equally sized samples")
    if not (np.isfinite(obs).all() and np.isfinite(sim).all()):
        raise ValueError("Samples must be finite")
    if min(obs.min(), sim.min()) < 0 or max(obs.max(), sim.max()) > 400:
        raise ValueError("Out-of-range samples; do not silently discard tails")
    no = np.histogram(obs, EDGES)[0]
    ns = np.histogram(sim, EDGES)[0]
    h = np.abs(np.log10(np.where(ns > 0, ns, 0.1) /
                         np.where(no > 0, no, 0.1))).sum() / np.count_nonzero(no)
    return float(h), no, ns


def mat_string(group, key):
    return "".join(chr(int(v)) for v in group[key][...].ravel())


def load_run(filename, channel):
    if not 1 <= channel <= 26:
        raise ValueError("Channel must be in 1..26")
    with h5py.File(filename, "r") as f:
        meta = f["meta_out"]
        cfg = meta["run_config"]
        if float(meta["nfail"][0, 0]) != 0:
            raise ValueError(f"RT failures in {filename}")
        is_s1 = channel <= 10
        obs = f["TA_MWRI_imag" if is_s1 else "TA_MWRI_sound"][channel-1 if is_s1 else channel-11]
        lon = f["Long_MWRI_imag" if is_s1 else "Long_MWRI_sound"][...]
        lat = f["Lat_MWRI_imag" if is_s1 else "Lat_MWRI_sound"][...]
        return dict(file=str(filename), physics=mat_string(cfg, "physics"),
                    inputs=mat_string(cfg, "input_identity"),
                    beam=float(cfg["beam"][0, 0]),
                    full=not bool(cfg["downsample"][0, 0]),
                    tb=f["TbMap"][channel-1], raw=f["TbMap_raw"][channel-1],
                    valid=f["valid_mask"][channel-1].astype(bool),
                    raw_valid=f["valid_mask_raw"][channel-1].astype(bool),
                    obs=np.asarray(obs), lon=lon, lat=lat)


def compare(files, channel, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    runs = [load_run(f, channel) for f in files]
    modes = [r["physics"] for r in runs]
    if len(set(modes)) != len(modes) or not {"MPH", "S1", "S3"}.issubset(modes):
        raise ValueError("Require distinct MPH, S1, S3 runs")
    ref = runs[0]
    for r in runs[1:]:
        if r["inputs"] != ref["inputs"] or r["beam"] != ref["beam"] or r["full"] != ref["full"]:
            raise ValueError("Inputs/processing differ; comparison is not controlled")
        for k in ("obs", "lon", "lat"):
            if not np.array_equal(r[k], ref[k], equal_nan=True):
                raise ValueError(f"Geometry/observations differ: {k}")
    common = np.logical_and.reduce([r["valid"] & np.isfinite(r["tb"]) for r in runs])
    common &= np.isfinite(ref["obs"])
    raw_common = np.logical_and.reduce([r["raw_valid"] & np.isfinite(r["raw"]) for r in runs])
    raw_common &= np.isfinite(ref["obs"])
    if common.sum() == 0:
        raise ValueError("No common valid samples")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    report = dict(channel=channel, n_common=int(common.sum()), bin_width_K=1,
                  n_common_raw=int(raw_common.sum()),
                  edges_K=[0, 400], zero_count=0.1, logarithm_base=10,
                  denominator="observed nonempty bins before zero replacement",
                  input_identity=ref["inputs"], full=ref["full"], beam=ref["beam"], models={})
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    max_bin_count = 0
    for r in runs:
        tb = r["tb"][common]
        h, no, ns = histfit(ref["obs"][common], tb)
        max_bin_count = max(max_bin_count, int(no.max()), int(ns.max()))
        h_raw, _, _ = histfit(ref["obs"][common], r["raw"][common])
        cold = tb[tb < 240]
        report["models"][r["physics"]] = dict(file=r["file"], h=h,
            h_raw_on_same_final_mask=h_raw,
            min_K=float(tb.min()), max_K=float(tb.max()),
            mean_below_240K=float(cold.mean()) if len(cold) else None,
            n_below_240K=len(cold))
        report["observed_nonempty_bins"] = int(np.count_nonzero(no))
        axes[0].plot(EDGES[:-1]+0.5, ns / ns.sum(), label=f'{r["physics"]}, h={h:.4f}')
        axes[1].plot(EDGES[:-1]+0.5, ns, label=r["physics"])
    axes[0].plot(EDGES[:-1]+0.5, no/no.sum(), color="black", label="Observed")
    axes[1].plot(EDGES[:-1]+0.5, no, color="black", label="Observed")
    for ax in axes:
        ax.set(xlabel="Brightness temperature (K)", xlim=(0, 400))
        ax.legend();ax.grid(alpha=0.2)
    axes[0].set_ylabel("Probability / 1 K bin")
    axes[1].set(ylabel="Count", yscale="log", ylim=(0.5, max(max_bin_count*2, 10)))
    fig.suptitle(f'CH{channel}: common sample n={common.sum()}, 1 K bins')
    fig.tight_layout();fig.savefig(output/"tb_distributions.png", dpi=160);plt.close(fig)
    mph = next(r for r in runs if r["physics"] == "MPH")
    diff_fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    for row, (field, mask) in enumerate((("raw", raw_common), ("tb", common))):
        for ax, control in zip(axes[row], ("S1", "S3")):
            r = next(r for r in runs if r["physics"] == control)
            d = mph[field] - r[field]; v = d[mask]
            report.setdefault("differences", {})[f"{field}_MPH_minus_{control}"] = dict(
                mean_K=float(v.mean()), median_K=float(np.median(v)),
                median_abs_K=float(np.median(abs(v))), p95_abs_K=float(np.percentile(abs(v),95)),
                max_abs_K=float(abs(v).max()))
            extent = max(float(np.percentile(abs(v), 99)), 0.1)
            im = ax.pcolormesh(ref["lon"], ref["lat"], np.where(mask, d, np.nan),
                               shading="auto", cmap="RdBu_r", vmin=-extent, vmax=extent)
            ax.set(title=f"{field}: MPH - {control}", xlabel="Longitude", ylabel="Latitude")
            diff_fig.colorbar(im, ax=ax, label="K", extend="both")
            report["differences"][f"{field}_MPH_minus_{control}"]["plot_limit_abs_K"] = extent
    diff_fig.tight_layout();diff_fig.savefig(output/"scheme_differences.png", dpi=160);plt.close(diff_fig)
    with (output/"metrics.json").open("w") as f:
        json.dump(report, f, indent=2, allow_nan=False)
    np.savez_compressed(output/"comparison_samples.npz", mask=common, obs=ref["obs"],
                        **{r["physics"]: r["tb"] for r in runs})
    print(json.dumps(report, indent=2))
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("files", nargs="+");p.add_argument("--channel", type=int, default=23)
    p.add_argument("--output", required=True)
    a = p.parse_args();compare(a.files, a.channel, a.output)
