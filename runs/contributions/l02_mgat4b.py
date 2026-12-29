"""Q9UQ53. MGAT4B adds a beta1,4 GlcNAc to the alpha1,3 arm.

PMID 17006639, recombinant human GnT-IVb expressed in COS7. Select
the biantennary G0 cohort followed by FUT8. Compare the first
modification only. Stop at a triantennary glycan without inferring
resistance to future core fucosylation. Retain distinct glycan backbones.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_fut8 import g0
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l11_slc35a5 import lumen
from runs.protein_turnover import degradation, synthesis


class GnTIVb(Component):
    source = (
        "Apparent Km 0.242 mM UDP-GlcNAc and 10.5 mM glycan acceptor. "
        "Borrow the latter for accessible G0 and assume 1 mM/U for "
        "both as in l02_dag1_m2. Use independent saturation, 1/T "
        "maximum turnover and up to two site pools per T."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    kd = parameter(0.242 * U, within=(0.001, 1000))
    ks = parameter(10.5 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    extend = cycle(
        rate=turnover * active * donor / (kd + donor) * substrate / (ks + substrate),
        per_cycle=[move(1, donor, released), move(1, substrate, product)],
        publish_extent=True,
    )


active = golgi_stock("active_mgat4b")
branched = golgi_stock("g0_triantennary_gntiv")
parts: tuple[Component, ...] = (
    GnTIVb(active=active, donor=lumen, substrate=g0, product=branched, released=udp),
    synthesis(active, 0.05 * U / T, source="Match FUT8 assumed 1 U supply."),
    degradation(active, 0.05 / T, source="Borrow FUT8 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, branched: 0 * U}
