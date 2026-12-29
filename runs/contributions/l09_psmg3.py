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


class PairChaperones(Component):
    source = (
        "R-HSA-9908041, PMID 31067643. PAC3:PAC4 heterodimer stabilizes "
        "alpha4/5/6. Assume reversible pairing, 1/T at unit free partner, "
        "0.5/T dissociation to retain 0.5 U pairs at 0.5 U each free. "
        "Niu et al. PMID 35579278 EV2 Tab3 row 8597, ~89800 PAC3 copies "
        "per primary hepatocyte total. No active fraction or copy/U "
        "calibration, so leave abundances illustrative."
    )
    pac3: Stock = reads_amount(U)
    pac4: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * pac3 * pac4,
                 per_cycle=[spend(1, pac3), spend(1, pac4), form(1, pair)],
                 publish_extent=True)
    release = cycle(rate=dissociation * pair,
                    per_cycle=[spend(1, pair), form(1, pac3), form(1, pac4)])


class RingBiogenesis(Component):
    source = (
        "Q9BT73 GO:0080129. Count assembled PAC3:PAC4, "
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


pac3 = cell.stock(cytosol, "free_psmg3", U)
pac4 = cell.stock(cytosol, "free_psmg4", U)
available = cell.stock(cytosol, "available_pac3_pac4", U)
alpha = cell.stock(cytosol, "standard_alpha_ring_kits", U)
beta = cell.stock(cytosol, "standard_beta_ring_kits", U)
ring = cell.stock(cytosol, "pac3_bound_alpha_ring", U)
half = cell.stock(cytosol, "half_proteasomes", U)
assembly = RingBiogenesis(chaperone=available, alpha=alpha, beta=beta, ring=ring, half=half, ready=free)
parts: tuple[Component, ...] = (
    assembly, Access(pool=available).named("pac3_access"),
    PairChaperones(pac3=pac3, pac4=pac4, pair=available),
    Access(pool=pac3).named("free_pac3_access"),
    Access(pool=pac4).named("free_pac4_access"),
    *(synthesis(s, 0.05 * U / T, source="Replace free monomers at 0.5 U each.")
      for s in (pac3, pac4)),
    *(degradation(s, 0.1 / T, source="Assume 10 T free lifetime, bound forms protected.")
      for s in (pac3, pac4)),
)
# Add equal alpha and beta kits for a production pulse. Each join adds
# one slot to free plus occupied capacity and accounts for two of each kit.
start: dict[Stock, Quantity] = {
    # For either subunit, free + available + ring changes only by turnover.
    pac3: 0.5 * U, pac4: 0.5 * U,
    available: 0.5 * U, alpha: 0 * U, beta: 0 * U, ring: 0 * U, half: 0 * U,
}
