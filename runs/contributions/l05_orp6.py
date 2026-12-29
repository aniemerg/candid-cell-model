"""OSBPL6 exchange is a hypothesis from Q9BZF3 row 666805 (ISS).
Borrow one-for-one PS/PI4P exchange from yeast Osh6p (PMID 26206936)
at an ER-plasma membrane contact. Do not infer a human ORP6 rate.
SAC1 cis activity in living cells (PMID 29461204) motivates hydrolysis
only after transfer to the ER, returning PI for the shared GPI pathway.
Use equal exchange coefficients in both directions and a twofold faster
phosphatase at 1 U stocks. Supply a surface PI4P pulse to initiate net
exchange. Lipid quantities refer to equal effective membrane areas."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions.l06_pigy import pi
from runs.contributions.l10_nak import phosphate_c


class ContactExchange(Component):
    source = __doc__
    carrier: Stock = reads_amount(U)
    sac1: Stock = reads_amount(U)
    er_ps: Stock = reads_amount(U)
    pm_ps: Stock = reads_amount(U)
    er_pi4p: Stock = reads_amount(U)
    pm_pi4p: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    catalysis = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    # ORP6 and ORP8 draw on the same two leaflets in either direction.
    er_ps_access = share(er_ps, capacity=ceiling * er_ps, grant=proportional)
    pm_ps_access = share(pm_ps, capacity=ceiling * pm_ps, grant=proportional)
    pm_pi4p_access = share(pm_pi4p, capacity=ceiling * pm_pi4p, grant=proportional)
    access = share(er_pi4p, capacity=ceiling * er_pi4p, grant=proportional)
    deliver = cycle(
        rate=encounter * carrier * er_ps * pm_pi4p,
        per_cycle=[spend(1, er_ps), spend(1, pm_pi4p), form(1, pm_ps), form(1, er_pi4p)],
        publish_extent=True,
    )
    reverse = cycle(
        rate=encounter * carrier * pm_ps * er_pi4p,
        per_cycle=[spend(1, pm_ps), spend(1, er_pi4p), form(1, er_ps), form(1, pm_pi4p)],
        publish_extent=True,
    )
    hydrolyze = cycle(
        rate=catalysis * sac1 * er_pi4p,
        per_cycle=[spend(1, er_pi4p), form(1, pi), form(1, phosphate)], publish_extent=True,
    )


carrier = cell.stock(cytosol, "contact_orp6", U)
sac1 = cell.stock(cytosol, "er_sac1", U)
er_ps = cell.stock(cytosol, "er_ps", U)
pm_ps = cell.stock(cytosol, "pm_ps", U)
er_pi4p = cell.stock(cytosol, "er_pi4p", U)
pm_pi4p = cell.stock(cytosol, "pm_pi4p", U)
reaction = ContactExchange(
    carrier=carrier,
    sac1=sac1,
    er_ps=er_ps,
    pm_ps=pm_ps,
    er_pi4p=er_pi4p,
    pm_pi4p=pm_pi4p,
    pi=pi,
    phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (carrier, sac1,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    carrier: 1 * U,
    sac1: 1 * U,
    er_ps: 1 * U,
    pm_ps: 0 * U,
    er_pi4p: 0 * U,
    pm_pi4p: 0 * U,
}
