"""Stable interfaces between full Human-GEM fluxes and live host reserves.

A transfer is a named projection of a *computed* flux, never an extra
Human-GEM reaction or an independent way to obtain the material.
"""

import csv

from .units import AA, DATA

SOURCE = DATA / "genome_data"
DIGEST = "168b2aad3cdb25a2ecebf04989ae683b570dcbf817afe2f22bb94705a2e4745d"
with (SOURCE / "medium/medium.csv").open() as f:
    FORMULAS = {r["name"]: r for r in csv.DictReader(f) if r["met_id"]}
# Gibco FBS lot U2908120RP, 29 mg/dL total cholesterol gives 0.075 mM
# equivalents at 10% v/v. Assume only 10% accessible to a free sterol
# transporter. No concurrent uptake of the lipoprotein or ester pools.
# See genome_data/sterols for the distinction between form and total.
FORMULAS["sterol"] = dict(exchange_id="MAR09285", role="serum", dmem_mM=0.0075, f12_mM=0.0075)
# Albumin equivalents at 10% serum. Use the ordinary 39-lot mean in
# DMEM and a dialyzed lot in the F12 assay. Concentrations are proxies
# for the unknown lots (genome_data/albumin). No free amino acid credit.
FORMULAS["albumin"] = dict(exchange_id="MAR09730", role="serum", dmem_mM=0.0372, f12_mM=0.0271)
BUFFER = tuple(k for k, r in FORMULAS.items() if r["role"] == "buffer")
SUPPLEMENTS = tuple(k for k in FORMULAS if k not in BUFFER)


def basal(recipe):
    return {k: float(FORMULAS[k][recipe + "_mM"] or 0) for k in SUPPLEMENTS}


def lipid_profiles():
    # Divide measurements by PC in the same sample. Gerl et al. wild
    # type (alpha-MEM and 10% FCS) excludes CE and CL. Supply the two
    # ratios from Kjellberg and Huang, respectively. See sterols/.
    with (SOURCE / "sterols/hela_lipid_classes.csv").open() as f:
        groups = {k: {} for k in ("Gerl", "Huang", "Kjellberg")}
        for r in csv.DictReader(f):
            if r["met_id"] and r["lipid_class"] != "PC":
                groups[r["source"].split()[0]][r["met_id"]] = float(r["ratio_to_pc"])
    mixed = {
        "MAM01451c": groups["Kjellberg"]["MAM01451c"],
        "MAM01589c": groups["Huang"]["MAM01589c"],
        **groups["Gerl"],
    }
    if len(mixed) != 8:
        raise ValueError("Expected eight companion lipids")
    return {
        "hela": mixed,
        "kjellberg": {**mixed, **groups["Kjellberg"]},
        "huang": {**mixed, **groups["Huang"]},
        "release": {},
    }


LIPIDS = lipid_profiles()


# Positive C, ATP and O2 transfers spend material. Each residue transfer
# is net production after releasing the amino acid delivered to a client.
# Host charging then consumes the ACTUAL mixture at this time exactly once.
CARBON = ("G6P", "F6P", "DHAP", "GAP", "3PG", "Pyr")
BATH_PORTS = (*SUPPLEMENTS, "FA", "Cho", "NH3")
PORTS = (
    *("aa_" + a for a in AA),
    *CARBON,
    "ATP",
    "ATP_m",
    "O2",
    "NADPH",
    "NADH",
    "lysosome_H",
    *("bath_" + k for k in BATH_PORTS),
)
# One integral per request suffices, because its entire reaction vector
# stays fixed within the accepted interval. Additional port integrals
# retain changing yields correctly across replanning and renewals.
LOADS = ("proteome", "membranes", "coenzymes", "albumin_in", "albumin_digest")
INTERFACE = {f"whole_{k}": () for k in (*LOADS, *PORTS)}
