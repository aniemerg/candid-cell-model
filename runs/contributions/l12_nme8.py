"""Q8N427, Reactome R-HSA-9969292 and R-HSA-9969540.
Resolve the NME8 requirement of l12_dnal1.rest in motile cilia.
One complement contains one DYNLT2, one DYNLT1 dimer,
one DYNLL1 dimer and a DYNLRB1/2
pair. Keep this committed cohort separate from the unresolved
DYNLL1/2 anchor sets of AMBRA1 and assembled ciliary dynein-2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_dnal1 import rest
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OuterComplement(Component):
    source = (
        "One NME8 per arm equivalent. Treat completion as availability "
        "of matched subunits without asserting an isolated light-chain "
        "complex. Assume 1 T encounter at unit partners and 2 T escape "
        "before recruitment to either core. DNAL1 and DNAL4 are charged "
        "at that later step. No kinase activity inferred from membership."
    )
    subunit: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    complete = cycle(rate=capture * subunit * partners,
                     per_cycle=[move(1, partners, ready), spend(1, subunit)], publish_extent=True)
    separate = cycle(rate=release * ready,
                     per_cycle=[move(1, ready, partners), form(1, subunit)])


nme8 = cell.stock(cytosol, "outer_arm_nme8", U)
partners = cell.stock(cytosol, "oda_tctex_lc8_roadblock_sets", U)
parts: tuple[Component, ...] = (OuterComplement(subunit=nme8, partners=partners, ready=rest),)
# Vary NME8 with equal proximal and distal cores. Count one NME8 in
# rest and in each assembled, packaged, transported or docked arm.
start: dict[Stock, Quantity] = {nme8: 0 * U, partners: 0 * U}
