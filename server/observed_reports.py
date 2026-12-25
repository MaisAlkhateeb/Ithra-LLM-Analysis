"""Build, verify and privately archive four independent observed-response reports."""
import argparse
import csv
import hashlib
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

if not __debug__:
    raise RuntimeError("Please enable Python assertions for validation.")
sys.dont_write_bytecode = True
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np
import pandas as pd
from observed_cover import merge
from observed_workbook import build_workbook

HERE = Path(__file__).resolve().parent
MODELS = ("M1U", "M1W", "M2U", "M2W")
INPUTS = ("private.csv", "countries.csv")
STEPS = ("M4D", "M4E", "M4F", "M4H")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def validate(work):
    d = pd.read_csv(work / INPUTS[0])
    g = pd.read_csv(work / INPUTS[1])
    items = d[[f"Q2026_LLMDEPENDr{i}" for i in range(7, 13)]]
    n = items.isin([1, 2, 3, 4]).sum(axis=1)
    take = d.QAGE.between(18, 84) & d.Q2023ET8_NEW.eq(1) & n.ge(4)
    assert len(d) == d.UniqueID.nunique() == 40002
    assert take.sum() == 32787 and n[take].eq(6).sum() == 30075
    assert n[take].sum() == 193488 and items[take].eq(5).sum().sum() == 3234
    assert np.isfinite(d.allwt[take]).all() and d.allwt[take].gt(0).all()
    assert len(g) == g.Country.nunique() == 50 and g.Region.nunique() == 7
    assert set(g.Country_code) == set(d.QCOUNTRY[take])


def intact(latest, fingerprint):
    try:
        if (latest / ".fingerprint").read_text() != fingerprint:
            return False
        for code in MODELS:
            path = latest / f"Ithra_{code}_32787.zip"
            if Path(str(path) + ".sha256").read_text() != f"{digest(path)}  {path.name}\n":
                return False
        return True
    except OSError:
        return False


def package(work, run, code, info):
    name = f"Ithra_{code}_32787"
    root = work / "parts" / code
    folder = root / "output"
    book = folder / "M4D" / "Ithra_Prevalence.xlsx"
    build_workbook(work / "recomputed" / "M4D", code, book)
    with ZipFile(book) as z:
        assert z.testzip() is None
    pages = merge(folder, code)
    assert pages == 38
    pairs = pd.read_csv(folder / "M4D" / "Country_pairs.csv")
    assert len(pairs[["Country_A","Country_B"]].drop_duplicates()) == 1225
    assert len(pairs) == 14 * 1225
    assert pairs.groupby(["Measure","Outcome"]).size().eq(1225).all()
    (folder / "run_info").mkdir(exist_ok=True)
    (folder / "run_info" / "observed.txt").write_text(f"Model {code}\n" + info)
    (root / "README.txt").write_text(
        f"Ithra 2026 | {code} | Observed responses\n\n"
        "Start with output/Ithra_Results.pdf. Use its bookmarks or Report_order.csv.\n"
        "Open output/M4D/Ithra_Prevalence.xlsx for country and regional comparisons.\n"
        "M1 averages the six item agreement percentages. M2 counts participants\n"
        "with at least four observed endorsements. U uses unit weights. W uses\n"
        "allwt within countries. International prevalence gives countries equal weight.\n"
        "There are 32,787 eligible users and 30,075 with all six ratings.\n"
        "M4A and M4B document eligibility and coding. M4D covers prevalence, M4E\n"
        "reliability, M4F associations and M4H observed sensitivity analyses.\n"
        "These packages exclude imputation, Bayesian fits, invariance and confidential\n"
        "external comparisons. Keep the aggregate results in approved storage.\n"
    )
    paths = sorted(p for p in root.rglob("*") if p.is_file())
    for p in paths:
        assert not p.is_symlink() and p.suffix in {".csv", ".pdf", ".xlsx", ".txt"}
        if p.suffix == ".csv":
            with p.open(encoding="utf-8-sig") as f:
                headers = {s.lower().strip() for s in next(csv.reader(f))}
            assert not headers.intersection({"uniqueid", "id", "respondent_id", "participant_id"})
    manifest = root / "MANIFEST.sha256"
    manifest.write_text("".join(f"{digest(p)}  {p.relative_to(root)}\n" for p in paths))
    archive = run / (name + ".zip")
    with ZipFile(archive, "x", compression=ZIP_DEFLATED, compresslevel=6) as out:
        for p in paths + [manifest]:
            out.write(p, name + "/" + p.relative_to(root).as_posix())
    with ZipFile(archive) as z:
        assert z.testzip() is None
    Path(str(archive) + ".sha256").write_text(f"{digest(archive)}  {archive.name}\n")


def main():
    os.umask(0o077)
    cli = argparse.ArgumentParser(description=__doc__)
    src = cli.add_mutually_exclusive_group(required=True)
    src.add_argument("--source", type=Path, help="Existing refit project with three cached RDS inputs")
    src.add_argument("--prepared", type=Path, help="Private directory with matching pre-exported CSV inputs")
    cli.add_argument("--out", required=True, type=Path)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    store = args.out.resolve()
    store.mkdir(parents=True, exist_ok=True)
    latest = store / "latest"

    def status(message):
        print(message, flush=True)
        if not args.check:
            (store / "status.txt").write_text(message + "\n")

    with tempfile.TemporaryDirectory(prefix=".work-", dir=store) as td:
        work = Path(td)
        if args.source:
            subprocess.run(["Rscript", "--vanilla", str(HERE / "observed_input.R"),
                            str(args.source.resolve()), td], check=True)
        else:
            for f in INPUTS:
                shutil.copyfile(args.prepared / f, work / f)
        validate(work)
        if args.check:
            status("PASS | 32,787 eligible, 30,075 complete, 50 countries, 7 regions. No analyses run.")
            return
        sources = sorted(f for f in HERE.glob("observed*") if f.is_file())
        code_hash = hashlib.sha256("".join(f.name + digest(f) for f in sources).encode()).hexdigest()
        fingerprint = code_hash + "".join(digest(work / f) for f in INPUTS)
        if intact(latest, fingerprint):
            status("COMPLETE | Reused the four verified ZIPs in " + str(latest))
            return
        for step in STEPS:
            (work / "recomputed" / step).mkdir(parents=True)
        flags = ["--input", "recomputed/M4D", "--output", "parts"]
        for step, opts in [("primary", []), ("metrics", []), ("details", []),
                           ("figures_d", flags), ("figures_f", []), ("tables", flags),
                           ("diagnostics", ["--input", "recomputed", "--output", "parts"])]:
            status("RUNNING | " + step)
            subprocess.run([sys.executable, "-B", str(HERE / f"observed_{step}.py"), *opts],
                           cwd=work, check=True)
        now = datetime.now(timezone.utc)
        run = Path(tempfile.mkdtemp(prefix=now.strftime("run-%Y%m%dT%H%M%SZ-"), dir=store))
        info = (f"UTC {now.isoformat()}\nReporting source SHA-256 {code_hash}\n"
                f"Python {platform.python_version()}\n" +
                "".join(f"{p} {version(p)}\n" for p in ("numpy","pandas","scipy","reportlab","pypdf")) +
                "Rechecked M4A and M4B. Computed M4D, M4E, M4F and M4H.\n"
                "Parallel analysis used 500 permutations. Pair intervals used 999 bootstrap draws.\n")
        for code in MODELS:
            status("PACKAGING | " + code)
            package(work, run, code, info)
        (run / ".fingerprint").write_text(fingerprint)
        assert intact(run, fingerprint)
        new_link = store / ("." + run.name)
        new_link.symlink_to(run.name, target_is_directory=True)
        new_link.replace(latest)
        status("COMPLETE | Four verified ZIPs in " + str(latest))


if __name__ == "__main__":
    main()
