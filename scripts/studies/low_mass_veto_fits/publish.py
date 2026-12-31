"""Verify the staged comparison and publish the files referenced in the report."""
from html.parser import HTMLParser
from pathlib import Path
import argparse
import shutil

STUDY = "261216_lowMassVetoFits"
STAGE = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis") / STUDY / "plots"
PUBLIC = Path("/home/submit/david_w/public_html/CMS/WMass") / STUDY


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.files = set()

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            self.files.add(Path(dict(attrs)["href"]))


def artifacts(stage=STAGE, checks=False):
    links = Links()
    links.feed((stage / "report.html").read_text(encoding="utf-8"))
    if checks:
        links.files.remove(Path("../report.html"))
        assert (PUBLIC / "report.html").is_file()
        if any(p.suffix not in (".pdf", ".png") for p in links.files):
            raise ValueError("Only figure links are permitted in the public summary")
    figures = {p.with_suffix("") for p in links.files if p.suffix in (".pdf", ".png")}
    if len(figures) != (6 if checks else 16):
        raise ValueError(f"Unexpected number of figures: {len(figures)}")
    extensions = (".png", ".pdf") if checks else (".png", ".pdf", ".log")
    files = links.files | {p.with_suffix(ext) for p in figures for ext in extensions}
    files.add(Path("report.html"))
    for name in files:
        if name.is_absolute() or ".." in name.parts or name.suffix not in {".pdf", ".png", ".log", ".csv", ".html", ".json"}:
            raise ValueError(f"Unexpected artifact {name}")
        path = stage / name
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing or empty artifact {path}")
        magic = {".pdf": b"%PDF", ".png": b"\x89PNG"}.get(path.suffix)
        if magic:
            with path.open("rb") as stream:
                if stream.read(len(magic)) != magic:
                    raise ValueError(f"Invalid figure {path}")
        if name.suffix == ".log" and "command" not in path.read_text():
            raise ValueError(f"Missing command in {path}")
    return sorted(files, key=lambda p: (p.name == "report.html", str(p)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checks", action="store_true")
    args = parser.parse_args()
    stage = STAGE.parent / "checks/share" if args.checks else STAGE
    public = PUBLIC / "checks" if args.checks else PUBLIC
    files = artifacts(stage, args.checks)
    for name in files:
        target = public / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(stage / name, target)
        if target.read_bytes() != (stage / name).read_bytes():
            raise IOError(str(target))
    print(f"Published {len(files)} files to {public}")
