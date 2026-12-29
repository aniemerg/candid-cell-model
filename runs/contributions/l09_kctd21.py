"""Q4G0X4. PMID 21472142 links KCASH2/KCTD21 to CUL3 and
HDAC1 ubiquitination. Borrow that substrate relationship for a
nuclear pulse. Assume free HDAC1 is eligible before incorporation
into reader complexes and exclude SUMO1-committed HDAC1. Compare
DNMT3A-associated HDAC1 and SUMO recycling at matched HDAC input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_cbx4_sumo import hdac
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import Assembly, core_n, nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HDACRecognition(PerRecognition):
    source = (
        "Assume one effective HDAC1 client per active KCTD21 "
        "assembly. Borrow 1 T unit encounter and package transfer "
        "and 2 T escape rates. Count a KCTD21 oligomer in paired "
        "CUL3 allocation units. Exact stoichiometry unresolved."
    )


adaptor, active, held, tagged, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "available_kctd21_sets", "active_crl3_kctd21", "kctd21_hdac1",
        "tagged_hdac1", "proteasome_hdac1", "ub_route_hdac1_peptides",
    )
)
# Include held in CUL3 and KCTD21, and all four client states in
# HDAC1 totals. Only the alternative SUMO route returns a SUMO.
parts: tuple[Component, ...] = (
    Assembly(core=core_n, adaptor=adaptor, active=active).named("assemble_kctd21"),
    HDACRecognition(ligase=active, client=hdac, bound=held, package=nuclear_donor, tagged=tagged),
    Access(pool=active).named("kctd21_active_access"),
    Access(pool=held).named("kctd21_held_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_hdac1"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_hdac1"),
    synthesis(adaptor, 0 * U / T, source="Optional KCTD21 pulse."),
    degradation(active, 0.1 / T, source="Borrow free CRL3-SPOP lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, active, held, tagged, busy, products)}
