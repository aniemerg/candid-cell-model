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
BUFFER = tuple(k for k, r in FORMULAS.items() if r["role"] == "buffer")
SUPPLEMENTS = tuple(k for k in FORMULAS if k not in BUFFER)


def basal(recipe):
    return {k: float(FORMULAS[k][recipe + "_mM"] or 0) for k in SUPPLEMENTS}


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
    *("bath_" + k for k in BATH_PORTS),
)
# One integral per request suffices, because its entire reaction vector
# stays fixed within the accepted interval. Additional port integrals
# retain changing yields correctly across replanning and renewals.
LOADS = ("proteome", "membranes", "coenzymes")
INTERFACE = {f"whole_{k}": () for k in (*LOADS, *PORTS)}
