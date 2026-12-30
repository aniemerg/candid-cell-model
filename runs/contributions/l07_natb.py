"""Initial acetylation of an additional cytosolic beta-actin cohort.

P61599 PMID 34230638 supports NatB chemistry. Use the actin substrate
class (PMC10872616, PMID 36173861), distinct from the Asn example
RHEA:50484. Collapse completion and folding after initiator acetylation,
assuming ample chaperones. Buffer protons. Keep generic ACTB translation
delivering mature chains and start this separate pulse empty.

At equal 0.5 U nascent pulses, reducing NatB initially reduces entry to
ACTMAP and leaves more donor for NAA80. Each transferred chain costs one
acetyl-CoA here and yields one CoA. ACTMAP releases that acetyl group
on methionine, so passage through NAA80 costs a second donor. The slow
elongation bypass in l01_naa80 skips only that second expenditure.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_actmap import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InitiatorAcetylation(Component):
    source = __doc__
    natb: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    # Borrow the illustrative unsaturated NAA80 scale, no measured NatB kcat.
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=transfer * natb * chain * acetyl,
                  per_cycle=[move(1, chain, folded), move(1, acetyl, released)],
                  publish_extent=True)


active = cell.stock(cytosol, "active_naa20_naa25_natb", U)
nascent = cell.stock(cytosol, "actb_initiator_unmodified", U)
parts: tuple[Component, ...] = (
    # Ribosome capture competes with loss of the available complex.
    Access(pool=active).named("nascent_natb_access"),
    InitiatorAcetylation(natb=active, chain=nascent, folded=precursor,
                         acetyl=donor, released=coa),
    synthesis(active, 0.05 * U / T, source="Assume 1 U steady assembled NAA20:NAA25 sets."),
    degradation(active, 0.05 / T, source="Borrow NAA80 20 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, nascent: 0 * U}
