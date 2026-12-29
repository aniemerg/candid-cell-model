"""Human kidney BGT1, optional basolateral GABA pulse.

P48065. PMID 7589472 measured apparent GABA Km 20 micromolar and
suggested 3 Na:2 Cl. Adopt the revised 3 Na:1 Cl per GABA in RHEA:70731
and PMID 28828607. This choice affects chloride expenditure. No betaine
competition or voltage feedback in the initial inward interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_taut import outside, inside, chloride_out, chloride_in
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_out, sodium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BgtOne(Component):
    source = (
        "Assume 20 micromolar/U for the GABA bath, placing half uptake "
        "at 1 U. Use TauT linear ion availability proxies, normalized "
        "to 0.3 U/T per U surface transporter at saturating GABA and "
        "3 U each sodium and chloride. Fixed favorable driving force."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    cl_o: Stock = reads_amount(U)
    cl_i: Stock = reads_amount(U)
    turnover = parameter((0.1 / 3) / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    uptake = cycle(rate=turnover * carrier * na_o * cl_o * bath / (bath + half),
                   per_cycle=[move(1, bath, cyt), move(3, na_o, na_i), move(1, cl_o, cl_i)],
                   publish_extent=True)


carrier = cell.stock(cytosol, "basolateral_bgt1", U)
route = BgtOne(carrier=carrier, bath=outside, cyt=inside, na_o=sodium_out, na_i=sodium_in,
               cl_o=chloride_out, cl_i=chloride_in)
supply = synthesis(carrier, 0 * U / T, source="Optional surface pulse.")
loss = degradation(carrier, 0.1 / T, source="Borrow TauT mean residence.")
# Loss here and LIN7A capture and uptake in l08_lin7a_bgt1 all draw on the surface carrier.
parts: tuple[Component, ...] = (route, supply, loss, Access(pool=carrier).named("basolateral_bgt1_access"))
# Compare ABAT and Na/K pump demand with matched bath and differing BGT1.
start: dict[Stock, Quantity] = {carrier: 0 * U}
