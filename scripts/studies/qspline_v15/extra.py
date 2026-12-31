"""Read quality and pair variables and extend the W/Z sample to high pT."""

from extract import run, out, mp, os, random, Path, base, patterns
from functools import partial

if __name__ == "__main__":
    d = out / "extension"
    d.mkdir(exist_ok=True)
    jobs = []
    for k in ["J", "Y", "K", "Pi", "W", "Z"]:
        files = (out / f"{k}.txt").read_text().splitlines()
        if k in ("W", "Z"):
            files = []
            for prod in sorted(base.glob(patterns[k])):
                fs = sorted(prod.glob("*/*/*.root"))
                random.Random(797).shuffle(fs)
                files += list(map(str, fs[: 120 if k == "W" else 240]))
        if os.environ["SLURM_ARRAY_TASK_ID"] == "0":
            (d / f"{k}.txt").write_text("\n".join(files) + "\n")
        jobs.extend((k, i, f) for i, f in enumerate(files))
    random.Random(42).shuffle(jobs)
    jobs = jobs[int(os.environ["SLURM_ARRAY_TASK_ID"]) :: int(os.environ["SLURM_ARRAY_TASK_COUNT"])]
    with mp.Pool(int(os.getenv("SLURM_CPUS_PER_TASK", 3))) as pool:
        list(pool.imap_unordered(partial(run, study=True), jobs))
