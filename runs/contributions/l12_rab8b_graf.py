"""PMID 32344433, endosomal Rab8B colocalization and MICAL1
scaffolding of GRAF-dependent export. Select preactivated Rab8B
on a tubular membrane, separate from the Rab8A oxidation route.
Test additional tubule formation from the existing AP1B cohort.
Turn off direct GRAF2 supply only if replacing it with a matched
ternary preload. No new cadherin, coat, or endosome exit rule.

At equal GRAF2 vary membrane Rab8B. Compare RhoA-GTP turnover,
MICAL1 available for actin oxidation and WDR44 cargo delivery.
Each assembly contains one Rab8B with GTP and one MICAL1. The
ternary additionally contains one GRAF2. Nucleotide retained
during this short scaffold interval, with exchange outside it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_graf2 import active, cargo, loaded, tubule
from runs.contributions.l12_rab8_mical1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TubuleSorting(Component):
    source = (
        "Assume spatial exclusion of Rho and actin substrates during "
        "coassembly. Match GRAF2 cargo sorting 0.8/(U T) and coat "
        "return, with one effective 1/(U T) encounter per partner "
        "and 2 T residence. No rate enhancement inferred."
    )
    complex_pool: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    sorting = parameter(0.8 / (U * T), nonnegative=True)
    divert = cycle(rate=sorting * complex_pool * coated, publish_extent=True,
                   per_cycle=[move(1, coated, waiting), form(1, adaptor), form(1, lattice)])


rab, pair, joint = states = tuple(cell.stock(cytosol, name, U) for name in (
    "tubular_rab8b_gtp", "rab8b_gtp_mical1", "rab8b_gtp_mical1_graf2",
))
parts: tuple[Component, ...] = (
    BAF45Binding(scaffold=rab, partner=free, assembled=pair).named("rab8b_mical1"),
    BAF45Binding(scaffold=pair, partner=active, assembled=joint).named("rab8b_graf2"),
    Access(pool=active).named("graf2_access"),
    Access(pool=pair).named("rab8b_mical1_access"),
    TubuleSorting(complex_pool=joint, coated=loaded, waiting=tubule,
                  adaptor=cargo.coat.adaptor, lattice=cargo.coat.lattice),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
