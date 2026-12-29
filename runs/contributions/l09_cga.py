"""An optional gonadotrope ER pulse. Count competent folded chains only.

R03 P01215 GO:0016914, GO:0005796 and reviewed UniProt P01215 Subunit.
Mol Endocrinol 20:1437 (2006) describes LH and FSH production in the
same pituitary gonadotropes. Count native heterodimers, one alpha per
beta. No assumed affinity difference, secretion or receptor response.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Pairing(Component):
    source = (
        "UniProt P01215. Assume irreversible pairing over a short pulse. "
        "Choose one T mean association at 1 U partner, comparable to COPII "
        "capture. Count one coat slot per dimer with luminal sorting implicit."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(
        rate=association * alpha * beta,
        per_cycle=[spend(1, alpha), spend(1, beta), form(1, dimer)],
        publish_extent=True,
    )


# Follow l11_copii compartment indexing. Each pathway retains its chain identity.
alpha = cell.stock(cytosol, "er_free_cga", U)


def route(name: str):
    beta, dimer, loaded, outbound, arrived = (
        cell.stock(cytosol, f"{name}_{stage}", U)
        for stage in ("er_beta", "er_dimer", "copii", "outbound", "golgi")
    )
    pairing = Pairing(alpha=alpha, beta=beta, dimer=dimer).named("pair_" + name)
    export = coat.Budding(
        cargo=dimer, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=arrived,
    ).named("export_" + name)
    return (pairing, export), (beta, dimer, loaded, outbound, arrived)


fsh, fsh_states = route("fsh")
lh, lh_states = route("lh")
parts: tuple[Component, ...] = (Access(pool=alpha).named("cga_access"), *fsh, *lh)
# Add the alpha pulse to start competition between equal synthetic beta supplies.
# Alpha remaining plus all dimer-bearing states counts the supplied CGA.
start: dict[Stock, Quantity] = {
    alpha: 0 * U, fsh_states[0]: 1 * U, lh_states[0]: 1 * U,
    **{s: 0 * U for s in (*fsh_states[1:], *lh_states[1:])},
}
