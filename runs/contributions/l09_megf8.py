"""Q7Z7M0. PMID 42190653, human MMM structure PDB 9QS6
supports MEGF8, MOSMO and MGRN1 acting on Smoothened. Restrict
to receptor already escaped from the cilium via l12_fbf1. Assume
access at the periciliary membrane and track to sorted internal
receptor, without return or inferred terminal degradation. Compare
TSG101 modification at fixed MGRN1. Count one ligase in MMM and
one receptor with a donor package in either downstream state.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_mgrn1 import active, donor
from runs.contributions.l09_rnf43 import FrizzledWithdrawal
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fbf1 import outside
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MmmAssembly(InhibitorBinding):
    source = (
        "One MOSMO per MEGF8 and one MGRN1 per membrane pair. "
        "Assume sequential 1/(U T) encounters with 0.5/T escape."
    )


class SmoEntry(FrizzledWithdrawal):
    source = (
        "Borrow RNF43 surface sorting at one 1 T encounter at "
        "unit ligase and package plus 2 T entry. Reuse MMM "
        "without assigning ubiquitin linkage or chain length."
    )


megf8, mosmo, pair, mmm, marked, internal = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "periciliary_megf8", "periciliary_mosmo", "megf8_mosmo",
        "megf8_mosmo_mgrn1", "tagged_periciliary_smo", "internal_tagged_smo",
    )
)
parts: tuple[Component, ...] = (
    MmmAssembly(inhibitor=megf8, partner=mosmo, bound=pair).named("megf8_mosmo_pair"),
    MmmAssembly(inhibitor=pair, partner=active, bound=mmm).named("megf8_mgrn1_capture"),
    Access(pool=pair).named("megf8_mosmo_access"),
    Access(pool=active).named("mgrn1_access"),
    SmoEntry(ligase=mmm, package=donor, surface=outside, marked=marked, sorted_pool=internal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
