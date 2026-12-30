"""Rebuild the compact licensed Human-GEM subnetwork from one pinned MAT file."""

import argparse
import hashlib
import io
import json
import re
from pathlib import Path
from urllib.request import urlopen

from scipy.io import loadmat

from runs.hela_gem.routes import PATHS, PPASE, identifier

HERE = Path(__file__).resolve().parent
REVISION = "142eb12c093b8c713967de3b3699e7a6d9196f13"
URL = f"https://raw.githubusercontent.com/SysBioChalmers/Human-GEM/{REVISION}/model/Human-GEM.mat"
DIGEST = "168b2aad3cdb25a2ecebf04989ae683b570dcbf817afe2f22bb94705a2e4745d"


def extract(source):
    if hashlib.sha256(source).hexdigest() != DIGEST:
        raise ValueError("Expected the v2.2.0 Human-GEM MAT file at the pinned commit")
    model = loadmat(io.BytesIO(source), simplify_cells=True)["humanGEM"]
    ids = {identifier(n) for path in PATHS.values() for n in path} | {identifier(PPASE)}
    names = dict(zip(model["genes"], model["geneShortNames"], strict=True))
    selected = {}
    mets = {}
    mat = model["S"].tocsc()
    for j, rid in enumerate(model["rxns"]):
        if rid not in ids:
            continue
        stoich = {}
        for p in range(mat.indptr[j], mat.indptr[j + 1]):
            i = mat.indices[p]
            key = model["mets"][i]
            stoich[key] = float(mat.data[p])
            mets[key] = dict(
                name=model["metNames"][i],
                compartment=key[-1],
                formula=str(model["metFormulas"][i]),
                charge=float(model["metCharges"][i]),
            )
        rule = model["grRules"][j]
        rule = rule if isinstance(rule, str) else ""
        selected[rid] = dict(
            name=model["rxnNames"][j],
            lb=float(model["lb"][j]),
            ub=float(model["ub"][j]),
            gpr=rule,
            symbols=re.sub(r"ENSG\d+", lambda m: names[m[0]], rule),
            stoich=stoich,
        )
    if selected.keys() != ids:
        raise ValueError(ids - selected.keys())
    return dict(
        attribution="Human-GEM contributors, Robinson et al. 2020, doi:10.1126/scisignal.aaz1482",
        license="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
        changes="Subset of reactions and metabolites. Gene symbols expanded from geneShortNames.",
        version=model["version"],
        revision=REVISION,
        sha256=DIGEST,
        source=URL,
        original_shape=list(mat.shape),
        bound_units="mmol/g dry weight/h",
        metabolites=mets,
        reactions=selected,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mat", type=Path, help="local release file, otherwise fetch pinned source")
    parser.add_argument("--out", type=Path, default=HERE / "network.json")
    args = parser.parse_args()
    if args.mat:
        source = args.mat.read_bytes()
    else:
        with urlopen(URL, timeout=120) as f:
            source = f.read()
    data = extract(source)
    args.out.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(f"{len(data['reactions'])} reactions, {len(data['metabolites'])} metabolites")


if __name__ == "__main__":
    main()
