"""Extract HeLa growth data. Usage: python extract.py <pnas.xlsx> <fig1.zip> development

Use reserved in place of development only after the forecast is frozen.
Requires openpyxl. Source checksums and definitions are in README.md.
"""
import csv
import gzip
import hashlib
import io
import sys
import zipfile
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
PNAS_SHA = "b575f9bbc50837bb11e545daf88905349c98887c0d60fb87b8ddc17cb11cb590"
FIG_SHA = "c59323b0b4febcdc77bbd832d5be10f8797722f207245666140cd66ed4cd7be4"


def check(path, sha):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != sha:
        raise ValueError("Unexpected source checksum")


def write(name, rows):
    rows = iter(rows)
    first = next(rows)
    with (HERE / name).open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(first), lineterminator="\n")
                w.writeheader()
                w.writerow(first)
                w.writerows(rows)


def mass_tracks(path, partition):
    sheet = openpyxl.load_workbook(path, read_only=True, data_only=True).worksheets[0]
    head = list(sheet.iter_rows(min_row=1, max_row=3, values_only=True))
    wanted = ("Expt #1", "Expt #2") if partition == "development" else ("Expt #3",)
    cols = [i for i in range(0, len(head[0]), 3) if head[1][i] in wanted]
    tracks = {i: [] for i in cols}
    for row in sheet.iter_rows(min_row=4, max_col=max(cols)+3, values_only=True):
        for i in cols:
            t, mass, event = row[i:i+3]
            if isinstance(t, (int, float)) and (isinstance(mass, (int, float)) or event):
                tracks[i].append((t, mass if isinstance(mass, (int, float)) else None, event))
    trajectories, summary = [], []
    for i, points in tracks.items():
        events = {e: t for t, _, e in points if e}
        birth, g1s, division = (events.get(e) for e in ("Birth", "G1/S", "Division"))
        valid = [(t, m) for t, m, _ in points if m is not None and m > 0
                 and (birth is None or t >= birth) and (division is None or t <= division)]
        first = valid[0][0] if valid else None
        last = valid[-1][0] if valid else None
        common = dict(experiment=head[1][i], cell_id=head[0][i])
        summary.append(dict(**common, birth_movie_h=birth, g1s_movie_h=g1s,
                            division_movie_h=division,
                            interdivision_h=division-birth if birth is not None and division is not None else None,
                            first_mass_movie_h=first, last_mass_movie_h=last,
                            left_mass_censored=int(first is None or birth is None or first > birth),
                            right_mass_censored=int(last is None or division is None or last < division),
                            mass_points=len(valid)))
        for t, m, event in points:
            if (m is None or m <= 0 or (birth is not None and t < birth)
                    or (division is not None and t > division)) and not event:
                continue
            if (birth is not None and t < birth) or (division is not None and t > division):
                continue
            trajectories.append(dict(**common, movie_h=t,
                                     since_birth_h=t-birth if birth is not None else None,
                                     dry_mass_pg=m if m is not None and m > 0 else None,
                                     event=event or ""))
    write(partition + "_mass_trajectories.csv.gz", trajectories)
    write(partition + "_mass_cells.csv.gz", summary)


def volume_snapshots(fig):
    with zipfile.ZipFile(fig) as z:
        raw = z.read("Figure1/Figure1A/volume_area_HeLa_hgem-mCherry_cell_cycle.xlsx")
    sheet = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True).active
    rows = sheet.iter_rows(values_only=True)
    next(rows)  # Skip labels above the grouped columns.
    bins = [(0, "mitosis_plus_1h"), (4, "mitosis_plus_4h"), (8, "mitosis_plus_6h"),
            (12, "g1s"), (16, "g1s_plus_4h")]
    result = []
    for row_number, row in enumerate(rows, 2):
        for i, label in bins:
            volume, area = row[i+2], row[i+1]
            if isinstance(volume, (int, float)) and volume > 0:
                result.append(dict(phase_bin=label, source_row=row_number,
                                   volume_um3=volume, area_um2=area))
    write("volume_phase_snapshots.csv.gz", result)


if __name__ == "__main__":
    pnas, fig, partition = sys.argv[1:]
    if partition not in ("development", "reserved"):
        raise ValueError("Choose development or reserved")
    check(pnas, PNAS_SHA)
    check(fig, FIG_SHA)
    mass_tracks(pnas, partition)
    if partition == "development":
        volume_snapshots(fig)
