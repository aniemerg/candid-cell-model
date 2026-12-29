"""A finite cytosolic assembly pulse supplies shared proteasome slots.

Q9BT73 IDA 651634 and IPI 651631 support proteasome and PAC4 contacts.
Human cryo-EM (doi:10.1038/s41467-024-52513-0) resolves PAC3/PAC4
on the alpha ring and dissociation during beta recruitment. Count each
ring kit as seven complementary subunits, separate from the added nuclear
germ-cell kits in l09_s20s. PAC1/PAC2 and POMP are assumed available.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RingBiogenesis(Component):
    source = (
        "Q9BT73 GO:0080129. Count competent PAC3 with excess PAC4, "
        "one pair per nascent alpha ring. Return it at beta recruitment "
        "and lump subsequent maturation into joining two half-particles. "
        "Assume one T per stage at unit inputs and immediate capping "
        "after maturation. Ignore retirement of mature cores in this pulse."
    )
    chaperone: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    build = cycle(
        rate=recruitment * chaperone * alpha,
        per_cycle=[spend(1, chaperone), spend(1, alpha), form(1, ring)],
    )
    extend = cycle(
        rate=completion * ring * beta,
        per_cycle=[spend(1, ring), spend(1, beta), form(1, chaperone), form(1, half)],
    )
    join = cycle(
        rate=pairing * half * half,
        per_cycle=[spend(2, half), form(1, ready)],
        publish_extent=True,
    )


available = cell.stock(cytosol, "available_pac3_pac4", U)
alpha = cell.stock(cytosol, "standard_alpha_ring_kits", U)
beta = cell.stock(cytosol, "standard_beta_ring_kits", U)
ring = cell.stock(cytosol, "pac3_bound_alpha_ring", U)
half = cell.stock(cytosol, "half_proteasomes", U)
assembly = RingBiogenesis(chaperone=available, alpha=alpha, beta=beta, ring=ring, half=half, ready=free)
parts: tuple[Component, ...] = (
    assembly, Access(pool=available).named("pac3_access"),
    synthesis(available, 0.05 * U / T, source="Assume effective PAC3 supply for 0.5 U free pairs."),
    degradation(available, 0.1 / T, source="Assume 10 T free lifetime. Ring-bound pairs protected."),
)
# Add equal alpha and beta kits for a production pulse. Each join adds
# one slot to free plus occupied capacity and accounts for two of each kit.
start: dict[Stock, Quantity] = {
    available: 0.5 * U, alpha: 0 * U, beta: 0 * U, ring: 0 * U, half: 0 * U,
}
