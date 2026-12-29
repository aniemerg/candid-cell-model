"""R-HSA-9759202, PMID 8710919. Restrict to filtered holo-TCN2
accessible to proximal tubule LRP2. Use the same external pulse as
CD320 only in the shared-access limit. Retain LRP2 for return and
pool B12 with l10_tcn2 for ABCD4 export. Track spent carrier separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_tcn2 import carrier, vitamin, pit
from runs.contributions.l11_lrp2 import surface, returning
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_zinc import lysosome, acid
from runs.protein_turnover import synthesis, degradation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RenalCobalamin(Component):
    source = (
        "One TCN2:B12 per megalin. Borrow GC capture 1/(U T) and "
        "0.5/T escape. Use CD320 loading 2/(U T) and 1 T entry. "
        "Deliver the intact complex."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    recycling: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    load = parameter(2 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=capture * receptor * ligand, per_cycle=[move(1, receptor, occupied), spend(1, ligand)])
    detach = cycle(rate=escape * occupied, per_cycle=[move(1, occupied, receptor), form(1, ligand)])
    select = cycle(rate=load * occupied * adaptor, per_cycle=[move(1, occupied, coated), spend(1, adaptor)])
    enter = cycle(rate=transit * coated,
                  per_cycle=[move(1, coated, recycling), form(1, lumen), form(1, adaptor)],
                  publish_extent=True)


class CarrierBreakdown(Component):
    source = (
        "R-HSA-3000263. PMID 11287214 reports TCII degradation by "
        "cathepsin L at pH 5 in vitro. Assume holo-TCN2 also accessible, "
        "without assigning exclusive specificity. Borrow CTSH 1/T turnover "
        "and 1 U substrate and acid midpoints, no pH calibration. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    liberate = cycle(rate=turnover * enzyme * lumen / (half + lumen) * acid / (1 * U + acid),
                     per_cycle=[move(1, lumen, released), form(1, fragments)], publish_extent=True)


lumen = cell.stock(lysosome, "intact_tcn2_b12", U)
ctsl = cell.stock(lysosome, "mature_lysosomal_ctsl", U)
occupied = cell.stock(cytosol, "lrp2_tcn2_b12", U)
coated = cell.stock(cytosol, "pit_lrp2_tcn2_b12", U)
fragments = cell.stock(lysosome, "spent_tcn2_equivalents", U)
parts: tuple[Component, ...] = (
    Access(pool=carrier).named("external_tcn2_access"),
    Access(pool=occupied).named("lrp2_tcn2_access"),
    RenalCobalamin(receptor=surface, ligand=carrier, occupied=occupied, adaptor=pit, coated=coated,
                    recycling=returning, lumen=lumen),
    # Cystatin F in l09_cst7 binds this enzyme beside the loss below.
    Access(pool=ctsl).named("mature_lysosomal_ctsl_access"),
    CarrierBreakdown(enzyme=ctsl, lumen=lumen, acid=acid, released=vitamin, fragments=fragments),
    synthesis(ctsl, 0.1 * U / T, source="Assume balanced mature delivery at unit enzyme."),
    degradation(ctsl, 0.1 / T, source="Borrow 10 T lysosomal enzyme lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (occupied, coated, fragments, lumen)}
start[ctsl] = 1 * U
