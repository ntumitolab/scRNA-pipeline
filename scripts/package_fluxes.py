"""Package precomputed RIPTiDe fluxes in ``results/fluxes/`` for GitHub Releases.

Sample folders are named ``<t_cell>_<subtype>_<treatment>_<patient>_<phase>``
(e.g. ``CD4_Active_Mock_291_G1``).  Samples sharing the first three fields
form a group (e.g. ``CD4_Active_Mock``).  This script:

1. Decompresses every ``flux_df.csv.xz`` in place, replacing it with
   ``flux_df.csv`` (what ``scripts/pathway_analysis.py`` expects).
2. Compresses each group into ``dist/fluxes_<group>.tar.xz``.  Archive
   entries are the sample folders themselves, so extracting with
   ``tar -xJf fluxes_<group>.tar.xz -C results/fluxes/`` restores
   ``results/fluxes/<sample>/...``.
3. Verifies every archive (sample set, one ``flux_df.csv`` per sample,
   no leftover ``.xz`` files) and writes ``dist/fluxes_sha256sums.txt``.
4. With ``--upload``, uploads the archives to the GitHub Release named by
   ``--tag`` (default ``precomputed-results-v1``) and appends a fluxes
   section to the release notes.  Existing assets are kept; use
   ``--clobber`` semantics via ``gh release upload --clobber``.

Only the Python standard library is used.  Run from the repo root:

    python scripts/package_fluxes.py                 # decompress + archive
    python scripts/package_fluxes.py --group CD4_Active_Mock   # one group
    python scripts/package_fluxes.py --upload        # upload + edit release
"""
import argparse
import hashlib
import shutil
import subprocess
import tarfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
FLUX_REL = Path("result/sampling_result/result/flux_df.csv")
RELEASE_MARKER = "## Precomputed fluxes (RIPTiDe sampling)"


def log(msg):
    print(msg, flush=True)


def discover_samples(fluxes_dir, group=None):
    """Return {group_key: [sample_dir, ...]} sorted, validating stem shape."""
    if not fluxes_dir.is_dir():
        raise SystemExit(f"fluxes directory not found: {fluxes_dir}")
    groups = {}
    for sample_dir in sorted(p for p in fluxes_dir.iterdir() if p.is_dir()):
        parts = sample_dir.name.split("_")
        if len(parts) != 5:
            raise SystemExit(
                f"unexpected sample folder name (expected 5 '_' fields): "
                f"{sample_dir.name}")
        key = "_".join(parts[:3])
        if group and key != group:
            continue
        groups.setdefault(key, []).append(sample_dir)
    if group and group not in groups:
        raise SystemExit(f"no samples found for group {group!r} in {fluxes_dir}")
    return groups


def flux_paths(sample_dir):
    base = sample_dir / FLUX_REL
    return base, Path(str(base) + ".xz")


def decompress_one(sample_dir):
    csv_path, xz_path = flux_paths(sample_dir)
    if not xz_path.exists() and csv_path.exists():
        return f"{sample_dir.name}: already decompressed"
    if not xz_path.exists():
        raise SystemExit(f"missing flux data for {sample_dir.name}: "
                         f"neither {csv_path} nor {xz_path} exists")
    if shutil.which("xz") is None:
        raise SystemExit("xz not found on PATH")
    # -k keep, -f overwrite a stale .csv, -T0 use all cores.
    subprocess.run(["xz", "-dkf", "-T0", str(xz_path)], check=True)
    if not csv_path.exists() or csv_path.stat().st_size == 0:
        raise SystemExit(f"decompression produced no/empty file: {csv_path}")
    with csv_path.open("rb") as fh:
        header = fh.readline()
    if not header.startswith(b",") or b"MAR" not in header:
        raise SystemExit(f"unexpected header in decompressed file: {csv_path}")
    xz_path.unlink()
    return f"{sample_dir.name}: decompressed -> {csv_path.name} ({csv_path.stat().st_size} bytes)"


def decompress_all(groups, workers=8):
    samples = [s for dirs in groups.values() for s in dirs]
    log(f"Decompressing {len(samples)} flux_df.csv.xz files ...")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for msg in pool.map(decompress_one, samples):
            log(f"  {msg}")
    # Re-scan only the directories we touched; a leftover .xz means failure.
    for dirs in groups.values():
        for s in dirs:
            if flux_paths(s)[1].exists():
                raise SystemExit(f"leftover .xz after decompression: {s}")
    log("Decompression done; no .xz files remain in processed groups.")


def archive_group(group, sample_dirs, fluxes_dir, out_dir):
    archive = out_dir / f"fluxes_{group}.tar.xz"
    tmp = out_dir / f".{archive.name}.tmp"
    if shutil.which("tar") is None or shutil.which("xz") is None:
        raise SystemExit("tar and xz are required to build archives")
    names = [s.name for s in sample_dirs]
    log(f"Archiving {group}: {len(names)} samples -> {archive}")
    with tmp.open("wb") as out:
        tar = subprocess.Popen(
            ["tar", "--sort=name", "--numeric-owner", "--owner=0", "--group=0",
             "-cf", "-", "-C", str(fluxes_dir), *names],
            stdout=subprocess.PIPE)
        xz = subprocess.Popen(["xz", "-T0", "-6"], stdin=tar.stdout,
                              stdout=out)
        tar.stdout.close()
        if tar.wait() != 0:
            xz.kill()
            raise SystemExit(f"tar failed for group {group}")
        if xz.wait() != 0:
            raise SystemExit(f"xz failed for group {group}")
    tmp.replace(archive)
    return archive


def verify_archive(archive, sample_dirs):
    expected = {s.name for s in sample_dirs}
    with tarfile.open(archive, "r:xz") as tf:
        members = tf.getmembers()
    files = [m for m in members if m.isfile()]
    tops = {m.name.split("/")[0] for m in members}
    csvs = [m for m in files if m.name.endswith("/flux_df.csv")]
    xzs = [m for m in files if m.name.endswith(".xz")]
    if tops != expected:
        raise SystemExit(f"{archive.name}: top-level folders {sorted(tops)} "
                         f"!= expected {sorted(expected)}")
    if len(csvs) != len(expected):
        raise SystemExit(f"{archive.name}: {len(csvs)} flux_df.csv files, "
                         f"expected {len(expected)}")
    if xzs:
        raise SystemExit(f"{archive.name}: still contains .xz files: "
                         f"{[m.name for m in xzs]}")
    log(f"  verified {archive.name}: {len(expected)} samples, "
        f"{len(files)} files, {archive.stat().st_size} bytes")
    return archive


def write_sha256sums(archives, out_dir):
    sums = out_dir / "fluxes_sha256sums.txt"
    lines = []
    for archive in sorted(archives, key=lambda p: p.name):
        h = hashlib.sha256()
        with archive.open("rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        lines.append(f"{h.hexdigest()}  {archive.name}")
    sums.write_text("\n".join(lines) + "\n")
    log(f"Wrote {sums} ({len(lines)} archives)")
    return sums


def release_notes(groups, archives):
    lines = [
        RELEASE_MARKER,
        "",
        "Precomputed RIPTiDe flux-sampling outputs (Step 5, "
        "`scripts/flux_sampling.py`) for all 248 samples.  Each archive "
        "contains one group (first three `_`-separated fields of the sample "
        "name, e.g. `CD4_Active_Mock`), with `flux_df.csv` already "
        "decompressed, ready for `scripts/pathway_analysis.py`.  Extract "
        "into `results/fluxes/` and skip Step 5:",
        "",
        "```bash",
        "tar -xJf fluxes_CD4_Active_Mock.tar.xz -C results/fluxes/",
        "```",
        "",
        "SHA-256 checksums are in `fluxes_sha256sums.txt`.",
        "",
        "| Archive | Samples |",
        "| --- | --- |",
    ]
    for group in sorted(groups):
        lines.append(f"| `fluxes_{group}.tar.xz` | {len(groups[group])} |")
    lines += ["", f"Total: {sum(len(v) for v in groups.values())} samples "
              f"in {len(groups)} groups."]
    return "\n".join(lines) + "\n"


def upload(tag, repo, archives, sums, groups):
    if shutil.which("gh") is None:
        raise SystemExit("gh not found on PATH; cannot upload")
    log(f"Uploading {len(archives)} archives + {sums.name} "
        f"to {repo} release {tag} ...")
    subprocess.run(
        ["gh", "release", "upload", tag, "--repo", repo, "--clobber", str(sums),
         *[str(a) for a in sorted(archives, key=lambda p: p.name)]],
        check=True, cwd=REPO_ROOT)
    current = subprocess.run(
        ["gh", "release", "view", tag, "--repo", repo, "--json", "body",
         "--jq", ".body"],
        check=True, capture_output=True, text=True, cwd=REPO_ROOT).stdout
    if RELEASE_MARKER in current:
        log("Release notes already contain the fluxes section; leaving as-is.")
        return
    notes = current.rstrip("\n") + "\n\n" + release_notes(groups, archives)
    notes_file = REPO_ROOT / "tmp" / f".release_notes_{tag}.md"
    notes_file.parent.mkdir(parents=True, exist_ok=True)
    notes_file.write_text(notes)
    subprocess.run(["gh", "release", "edit", tag, "--repo", repo,
                    "--notes-file", str(notes_file)],
                   check=True, cwd=REPO_ROOT)
    notes_file.unlink()
    log(f"Release {tag} notes updated.")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--fluxes-dir", type=Path, default=REPO_ROOT / "results" / "fluxes")
    parser.add_argument("--out-dir", type=Path, default=REPO_ROOT / "dist")
    parser.add_argument("--group", help="only process this group, e.g. CD4_Active_Mock")
    parser.add_argument("--skip-decompress", action="store_true")
    parser.add_argument("--skip-archive", action="store_true")
    parser.add_argument("--upload", action="store_true",
                        help="upload archives + checksums to the GitHub release")
    parser.add_argument("--repo", default="ntumitolab/scRNA-pipeline",
                        help="GitHub repo for --upload (explicit: gh otherwise "
                             "may infer the wrong remote when several exist)")
    parser.add_argument("--tag", default="precomputed-results-v1")
    args = parser.parse_args()
    args.fluxes_dir = args.fluxes_dir.resolve()
    args.out_dir = args.out_dir.resolve()

    groups = discover_samples(args.fluxes_dir, group=args.group)
    log(f"Found {sum(len(v) for v in groups.values())} samples "
        f"in {len(groups)} group(s).")

    if not args.skip_decompress:
        decompress_all(groups)
    archives = []
    for group in sorted(groups):
        archive = args.out_dir / f"fluxes_{group}.tar.xz"
        if not args.skip_archive:
            args.out_dir.mkdir(parents=True, exist_ok=True)
            archive = archive_group(group, sorted(groups[group]),
                                    args.fluxes_dir, args.out_dir)
        if not archive.exists():
            raise SystemExit(f"archive missing: {archive}")
        verify_archive(archive, sorted(groups[group]))
        archives.append(archive)
    sums = write_sha256sums(archives, args.out_dir)
    if args.upload:
        upload(args.tag, args.repo, archives, sums, groups)
    log("Done.")


if __name__ == "__main__":
    main()
