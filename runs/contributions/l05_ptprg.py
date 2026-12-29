"""P23470 RHEA:10684. PMC5930401 supports surface FGFR1
dephosphorylation by PTPRG with FGF1 and activation-loop readout.
Extrapolate to FGF2 occupancy. Assume rapid accompanying tail reset
without assigning Y766 specificity to PTPRG. Undo the lumped FGFR1
priming event, returning three phosphates per intact dimer with
water buffered. Protect docked receptors. Borrow 1/T per transfer
at unit catalyst and assume a three-transfer delay. Compare PLCG1
activation and PIP2 consumption with the same FGF2 supply."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, share, proportional
from runs.contributions.l05_fgfr1 import active as marked, pair
from runs.contributions.l10_nak import phosphate_c


class SurfaceFgfrReset(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(marked, capacity=ceiling * marked, grant=proportional)
    reset = cycle(rate=hydrolysis * active * marked / 3,
                  per_cycle=[move(1, marked, pair), form(3, pi)],
                  publish_extent=True)


active = cell.stock(cytosol, "surface_active_ptprg", U)
reaction = SurfaceFgfrReset(
    active=active,
    marked=marked,
    pair=pair,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
