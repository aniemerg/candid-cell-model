"""R-HSA-8849042, PMID 15471878. Model KHDRBS3 (SLM2)
tyrosine phosphorylation as one effective site blocking RNA
interaction over the pulse. PMID 28939043, cerebellar culture,
supports SLM2-dependent AS4 exclusion. Transfer this direction
to the optional NRXN1 cohort. Use separate SLM1- and SLM2-rich
inputs, without assuming the two normally coexist. Keep a single
unassisted AS4 inclusion exit in l04_slm1.

Compare matched neuronal SLM2 and precursor pulses with and without
nuclear PTK6 for exported AS4-minus RNA. Count one SLM2 in each
occupied complex, one PTK6 in docked and one phosphate in marked.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_slm1 as route
from runs.contributions.l04_srrm1 import Coactivation
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Slm2Mark(route.Slm1Mark):
    source = "Assume the same 1 T transfer at unit ATP as SLM1."


class Slm2Commitment(Coactivation):
    source = "Borrow SLM1 unit-partner capture and AS4 exclusion delays of 1 T each."


free, docked, marked, bound = (
    cell.stock(nucleus, name, U) for name in ("free_slm2", "ptk6_slm2", "slm2_py", "slm2_nrxn1")
)
parts: tuple[Component, ...] = (
    Access(pool=free).named("slm2_access"),
    Access(pool=docked).named("slm2_docked_access"),
    # Match SLM1 2/(U T) association and 0.5/T release.
    CapPartner(cap=free, partner=route.shared.kinase, occupied=docked).named("ptk6_slm2_bind"),
    Slm2Mark(bound=docked, marked=marked, kinase=route.shared.kinase, atp=route.atp_c, adp=route.adp_c),
    Slm2Commitment(free=free, pending=route.precursor, bound=bound, ready=route.minus,
                   capture=1 / (U * T), release=1 / T),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, docked, marked, bound)}
