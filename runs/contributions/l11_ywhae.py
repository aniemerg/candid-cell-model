"""Compare persistence of Rab35 exchange after an initial modified
DENND1A pulse with varying YWHAE. Each bound state retains two
phosphates, one GEF and one dimer. Only free marked GEF can reset.
Exchange replaces one GDP with GTP and leaves the complex intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_dennd1a import modified
from runs.contributions.l11_tbc1d10b import inactive, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MarkProtection(Component):
    source = (
        "R-HSA-8933452 selects YWHAE dimer. PMID 26055712 supports "
        "phosphorylation-dependent 14-3-3 association. Assume one "
        "dimer protects both sites from dephosphorylation without "
        "further changing the l11_dennd1a modified exchange rate. "
        "Borrow AS160 unit encounter, 2 T residence and 2/T access. "
        "PMID 35579278 EV2 Tab3 row 7605 hepatocyte DENND1A median "
        "67300 copies/cell does not resolve bound or localized U."
    )
    dimer: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    use = share(dimer, capacity=limit * dimer, grant=proportional)
    choice = share(marked, capacity=limit * marked, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * dimer * marked,
                 per_cycle=[move(1, marked, bound), spend(1, dimer)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, marked), form(1, dimer)])
    exchange = cycle(rate=activity * bound * resting * donor,
                     per_cycle=[move(1, resting, loaded), move(1, donor, displaced)], publish_extent=True)


dimer = cell.stock(cytosol, "available_ywhae_dimer", U)
bound = cell.stock(cytosol, "ywhae_dimer_phospho_dennd1a", U)
parts: tuple[Component, ...] = (
    MarkProtection(dimer=dimer, marked=modified, bound=bound, resting=inactive,
                   loaded=active, donor=gtp, displaced=gdp),
    synthesis(dimer, 0 * U / T, source="Optional preassembled epsilon homodimer pulse."),
    degradation(dimer, 0.05 / T, source="Assume 20 T free lifetime, ten binding residences."),
)
start: dict[Stock, Quantity] = {dimer: 0 * U, bound: 0 * U}
