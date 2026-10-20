"""Current static runtime inventory; never modify frozen/historical manifests."""
import csv
import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output", type=Path, default=Path("manifest_runtime_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ") + ".csv"))
args = parser.parse_args()
target = root / args.output
sidecar = Path(str(target) + ".md5")
if target.exists() or sidecar.exists():
    parser.error("Refuse to overwrite an existing manifest or checksum; choose a new --output")
catalog = json.loads((root / "tests/legacy_entrypoints.json").read_text())
files = [root/"README.md", root/"DOTLRT_FY3G_MWRI_Main_Ver8.m", root/"p3_resource_policy.m",
         root/"tests/legacy_entrypoints.json"]
files.extend(root / item["path"] for item in catalog["files"])
for folder in ("functions", "src", "mex", "tests", "analysis"):
    files.extend(f for f in (root/folder).rglob("*") if f.is_file() and
                 f.suffix.lower() in {".m", ".f90", ".f", ".mexa64", ".py"})
files.extend(f for f in (root/"data").rglob("*") if f.is_file() and
             not any(part.startswith("p3_main") for part in f.relative_to(root/"data").parts))
files.extend((root/"results"/"p3_softmie_lut_ref.mat", root/"results"/"p3_softmie_lut_ref.md5"))
files.extend((root/"logs").glob("*_build.mat"))
files.extend(f for f in (root/"results/all_high_frequency_regression_v1.mat",
    root/"results/all_channel_contracts_v1.mat", root/"results/all_channel_scene_reference_v1.mat",
    root/"results/all_channel_scene_default_v1.mat", root/"results/all_channel_scene_default_scope_v1.json",
    root/"results/all_channels_integration_20261017.json") if f.is_file())
# The approved quadrature backend also requires its explicit user decision and TB proof.
files.extend(f for f in (root/"logs/dd4_user_approval_20261017.json",
    root/"results/approved_dd4_mex_matlab_mrt_P3ICE_MPH_FAST_DD4_V1.mat",
    root/"results/dd4_adoption_20261017.json") if f.is_file())
files.extend((root/"results").glob("speed123_*_v1.json"))
files.extend((root/"results/speed123_native_parts_v1").glob("*.json"))
files.extend(f for f in (root/"logs/speed123_user_approval_20261017.json",) if f.is_file())


def md5(path):
    h = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(2**20), b""):
            h.update(chunk)
    return h.hexdigest()


rows = [(str(f.relative_to(root)), f.stat().st_size, md5(f)) for f in sorted(set(files))]
with target.open("x", newline="") as f:
    w = csv.writer(f);w.writerow(("path", "size_bytes", "md5"));w.writerows(rows)
with sidecar.open("x") as f:
    f.write(f"{md5(target)}  {target.name}\n")
print(f"STATIC_MANIFEST_PASS: {len(rows)} files; self-entry excluded; historical manifests retained")
