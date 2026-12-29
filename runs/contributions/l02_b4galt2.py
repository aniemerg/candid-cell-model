"""A neural N-glycan cohort diverts LacNAc into unsulfated HNK-1.

O60909, PMIDs 9405390 and 11588157. Follow the GlcNAc acceptor
reaction without alpha-lactalbumin. Treat the terminal sites in the
shared lactose module as eligible N-glycan branches in this context.
PMC3173110 mouse brain and in vitro binding data support association
of B4GALT2 with B3GAT1 (GlcAT-P). Assume rapid UDP-GlcA delivery as
in l12_b3gat3. Leave final sulfation unresolved.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l01_has1 import uronate
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l12_lactose import gal, modified, site
from runs.protein_turnover import degradation, synthesis


class NeuralBranch(Component):
    source = (
        "UDP-Gal Km 0.011 mM gives 0.11 U at assumed 0.1 mM/U. "
        "Exclude the 71 micromolar synthetic GlcNAc-B-S-pNP Km. "
        "Use dilute glycan rates at 1/T with unit enzyme and saturating "
        "donor. Apply PMC3173110 approximate 2.5-fold GlcAT-P efficiency "
        "increase to bound enzyme at low substrate. Assume 1:1 pairing "
        "on l12_lactose timescales and unchanged galactosylation."
    )
    galt: Stock = reads_amount(U)
    glcat: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    gal: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    lacnac: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    half = parameter(0.11 * U, within=(0.001, 1000))
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    extension = parameter(1 / (U * T), nonnegative=True)
    capping = parameter(1 / (U * U * T), nonnegative=True)
    gain = parameter(2.5, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    pair = cycle(rate=binding * galt * glcat,
                 per_cycle=[move(1, galt, bound), spend(1, glcat)])
    split = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, galt), form(1, glcat)])
    extend = cycle(rate=extension * (galt + bound) * site * gal / (half + gal),
                   per_cycle=[move(1, site, lacnac), move(1, gal, udp)], publish_extent=True)
    cap = cycle(rate=capping * (glcat + gain * bound) * lacnac * acid,
                per_cycle=[move(1, lacnac, product), move(1, acid, udp)], publish_extent=True)


galt = golgi_stock("active_b4galt2")
glcat = golgi_stock("active_b3gat1")
bound = golgi_stock("b4galt2_b3gat1")
product = golgi_stock("unsulfated_hnk1")
route = NeuralBranch(galt=galt, glcat=glcat, bound=bound, gal=gal, acid=uronate,
                     udp=udp, site=site, lacnac=modified, product=product)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (galt, glcat) for part in (
        synthesis(enzyme, 0 * U / T, source="Optional neural Golgi enzyme delivery."),
        degradation(enzyme, 0.05 / T, source="Match free B4GALT1 illustrative lifetime."),
    )),
    SharedDraw(pool=glcat).named("cytosol_golgi_active_b3gat1_shared_draw"),
    SharedDraw(pool=galt).named("cytosol_golgi_active_b4galt2_shared_draw"),
)
# Supply positive enzyme and uronate pulses. Compare B3GNT2 extension
# with and without pairing. Count one of each enzyme per complex and
# one terminal site per unsulfated HNK-1 product.
start: dict[Stock, Quantity] = {galt: 0 * U, glcat: 0 * U, bound: 0 * U, product: 0 * U}
