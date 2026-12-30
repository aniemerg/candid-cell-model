"""Connect nuclear RNA cap removal to NAD-dependent histone turnover.

O77932 RHEA:60880, PMID 28283058 and PMID 31101919 distinguish
intact NAD release by DXO from the cytosolic NUDT12 route returning
NMN. Count only eligible nuclear NAD-capped RNA, separately from the
NUDT12 input. Remove the cap adenosine with NAD, leaving a shortened
5'-monophosphate RNA. First excision follows in l04_dxo_digest. Assume water
and metal available, protons implicit. No NMNAT1 step for intact NAD.

Compare 0.1 and 1 U nuclear DXO at fixed capped pulse and H4K16ac.
Track SIRT1 substrate use and nicotinamide production. One NAD
equivalent moves from the cap into the same nuclear pool as NMNAT1
product. Count remaining capped plus all downstream RNA as the fixed
backbone cohort and include transfer extent in the free NAD balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_sirt1 import nad
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class NuclearDeNadding(Component):
    source = (
        "O77932. Assume low substrate occupancy. Borrow cytosolic "
        "NUDT12 1/T cleavage hazard at 1 U active enzyme for comparison."
    )
    enzyme: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    shortened: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * capped,
        per_cycle=[move(1, capped, shortened), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_dxo", U)
capped = cell.stock(nucleus, "nad_capped_rna", U)
shortened = cell.stock(nucleus, "dxo_monophosphate_rna", U)
route = NuclearDeNadding(enzyme=active, capped=capped, shortened=shortened, released=nad)
# DXO (UniProt O77932, RHEA:60880) supplies the nucleus pool read by NuclearDeNadding.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "DXO", active, 0.05 * U / T,
    source='Effective production and nuclear entry of active DXO.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow NUDT12 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, capped: 0 * U, shortened: 0 * U}
start.update(expression_birth.start)
