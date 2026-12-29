"""Contact-site exchange followed by ER PI4P hydrolysis.

Q9BZF1 row 666741 (IDA, PMID 26206935). Chung et al. found ORP5/8
countertransport at ER-plasma membrane contacts. Follow a PS-rich ER
and PI4P-rich surface pulse with effective 1:1 exchange and a Sac1 sink.
Resolve headgroups and leaflet locations, leaving acyl chains pooled.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pitpna import er_pi
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OrpExchange(Component):
    source = (
        "Assume exchange at established contacts proportional to both "
        "accessible substrates. Symmetric reverse term permits backflow. "
        "SACM1L hydrolysis drains ER PI4P into PITPNA-accessible PI, "
        "separate from PI designated for GPI synthesis. Water implicit."
    )
    carrier: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    er_ps: Stock = reads_amount(U)
    pm_ps: Stock = reads_amount(U)
    pm_pip: Stock = reads_amount(U)
    er_pip: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    # At unit substrates assume 1 T exchange and twice as fast hydrolysis
    # to test the sustained gradient proposed in PMID 26206935.
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(2 / (U * T), nonnegative=True)
    forward = cycle(rate=exchange * carrier * er_ps * pm_pip,
                    per_cycle=[move(1, er_ps, pm_ps), move(1, pm_pip, er_pip)], publish_extent=True)
    reverse = cycle(rate=exchange * carrier * pm_ps * er_pip,
                    per_cycle=[move(1, pm_ps, er_ps), move(1, er_pip, pm_pip)], publish_extent=True)
    hydrolyze = cycle(rate=turnover * enzyme * er_pip,
                      per_cycle=[spend(1, er_pip), form(1, pi), form(1, phosphate)], publish_extent=True)


orp8 = cell.stock(cytosol, "contact_orp8", U)
sac1 = cell.stock(cytosol, "active_er_sacm1l", U)
er_ps = cell.stock(cytosol, "er_ps", U)
pm_ps = cell.stock(cytosol, "pm_ps", U)
pm_pip = cell.stock(cytosol, "pm_pi4p", U)
er_pip = cell.stock(cytosol, "er_pi4p", U)
route = OrpExchange(carrier=orp8, enzyme=sac1, er_ps=er_ps, pm_ps=pm_ps, pm_pip=pm_pip,
                    er_pip=er_pip, pi=er_pi, phosphate=phosphate_c)
parts: tuple[Component, ...] = (route, *(
    process for protein in (orp8, sac1) for process in (
        synthesis(protein, 0.02 * U / T, source="Balanced contact-site supply at 1 U."),
        degradation(protein, 0.02 / T, source="Borrow 50 T lifetime from Golgi SGMS1 scenario."),
    )
))
# Add 1 U ER PS and PM PI4P. PS is conserved. PI4P loss equals PI
# formation before onward PITPNA loading and PI3P patch delivery.
start: dict[Stock, Quantity] = {
    orp8: 1 * U, sac1: 1 * U, er_ps: 0 * U, pm_ps: 0 * U, pm_pip: 0 * U, er_pip: 0 * U,
}
