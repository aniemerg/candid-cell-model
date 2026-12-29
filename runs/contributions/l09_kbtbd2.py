"""Q8IY47. PMID 27708159 links KBTBD2 to p85alpha turnover
and excess p110-free p85alpha to IRS1 competition in mouse fat
cells. Borrow the mechanism for an optional human pulse. Select
only unpartnered p85alpha for degradation. Do not remove intact
class IA PI3K. Compare productive IRS1 occupancy and PIP3 at
fixed insulin, inhibitor pulse and varying KBTBD2 supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tns2 import marked, EffectorBinding
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Assembly, Tagging, core_c
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InertDocking(EffectorBinding):
    source = (
        "Assume equal access and 2 T residence as for intact PI3K "
        "at the modeled Y612 site. While occupied, protect both "
        "inhibitor and site. No lipid catalysis without p110."
    )


adaptor, active, client, blocked, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "available_kbtbd2_sets", "active_crl3_kbtbd2", "p110_free_p85alpha",
        "irs1_py612_p85alpha_alone", "k48_tagged_p85alpha", "proteasome_p85alpha",
        "p85alpha_peptide_equivalents",
    )
)
# Blocked holds one IRS1 and one p85alpha. Tagging consumes one
# precharged K48 package. Busy retains one proteasome slot.
parts: tuple[Component, ...] = (
    InertDocking(site=marked, free=client, bound=blocked),
    Access(pool=client).named("unpaired_p85alpha_access"),
    Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_kbtbd2"),
    Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_p85alpha"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_p85alpha"),
    Process(bound=busy, free=free, products=products).named("process_p85alpha"),
    synthesis(adaptor, 0 * U / T, source="Optional free KBTBD2 pulse."),
    degradation(active, 0.1 / T, source="Borrow 10 T assembled CRL3 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, active, client, blocked, tagged, busy, products)}
