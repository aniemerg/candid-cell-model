"""Restrict the cytosolic Ile pulse to an eligible U30 isoacceptor.
Compare early IARS1 charging and ternary recruitment with equal total RNA.
Count free, occupied, modified, charged and presented molecules. Merge
modification histories on charging with no inferred catalytic preference.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l06_iars1 as ile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class IleIsomerization(Component):
    source = (
        "Q9UJJ7 PMID 41136621 and 41698914. Human tRNA mapping shows "
        "RPUSD1-dependent Psi30 on cytosolic Ile tRNA. Reported 20% "
        "occupancy in one isoacceptor is context-specific. Assume accessible "
        "free substrate, unit binding and turnover, 2/T common access "
        "and unchanged IARS1 kinetics after release."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sites = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    acceptors = share(free, capacity=ceiling * free, grant=proportional)
    supply = share(amino, capacity=ceiling * amino, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * free, per_cycle=[move(1, free, bound), spend(1, enzyme)])
    release = cycle(rate=turnover * bound, per_cycle=[move(1, bound, modified), form(1, enzyme)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_rpusd1", U)
bound = cell.stock(cytosol, "rpusd1_ile_u30", U)
marked = cell.stock(cytosol, "trna_ile_psi30", U)
parts: tuple[Component, ...] = (
    IleIsomerization(enzyme=active, free=ile.free, bound=bound, modified=marked, amino=ile.ile),
    ile.IleCharging(ligase=ile.active, free=ile.ile, empty=marked, charged=ile.charged,
                    atp=ile.atp_c, released=ile.amp, phosphate=ile.ppi).named("charge_ile_psi30"),
    synthesis(active, 0 * U / T, source="Optional RPUSD1 pulse on the U30 cohort."),
    degradation(active, 0.05 / T, source="Borrow IARS1 illustrative free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U, marked: 0 * U}
