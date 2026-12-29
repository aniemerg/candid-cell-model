"""Q7Z7M0. PMID 42190653, human MMM structure PDB 9QS6
supports MEGF8, MOSMO and MGRN1 acting on Smoothened. Restrict
to receptor already escaped from the cilium via l12_fbf1. Assume
access at the periciliary membrane and track to sorted internal
receptor, without return or inferred terminal degradation. Compare
TSG101 modification at fixed MGRN1. Count one ligase in free or SMO-bound MMM,
one untagged receptor per bound complex and
one receptor with a donor package in either downstream state.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_mgrn1 import active, donor
from runs.contributions.l09_btrc import PerRecognition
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


class SmoRecognition(PerRecognition):
    source = (
        "Q8NHV5. PMID 42190653 intramembrane degron recognition "
        "by human MMM. Assume one SMO per complex, 1/(U T) docking "
        "and 0.5/T release as in assembly, then 1/(U T) transfer "
        "of one donor package. Occupancy prevents MMM dissociation "
        "and lateral ciliary entry. Linkage and length unresolved."
    )


class SmoEntry(Component):
    source = "Keep the original RNF43-like 2 T uptake interval after tagging."
    marked: Stock = reads_amount(U)
    sorted_pool: Stock = reads_amount(U)
    uptake = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=marked, target=sorted_pool, rate=uptake * marked)


bound = cell.stock(cytosol, "megf8_mosmo_mgrn1_smo", U)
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
    Access(pool=mmm).named("mmm_access"),
    Access(pool=bound).named("mmm_smo_access"),
    SmoRecognition(ligase=mmm, package=donor, client=outside, bound=bound, tagged=marked),
    SmoEntry(marked=marked, sorted_pool=internal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, bound)}
