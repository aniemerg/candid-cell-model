"""P11168 RHEA:34915. Human GLUT2 expressed in Xenopus oocytes,
PMID 8457197. Use galactose Km 85.5 mM with GALM's assumed 1 mM/U.
Exclude the dehydroascorbate assay and hepatocyte whole-protein
half-lives, which lack a mapping to intestinal surface residence.

Apical LCT and SGLT1 supply cytosolic sugar that can feed GALK1
or leave for the interstitium. Borrow GALM's 1:2 alpha:beta split
for rapidly equilibrated external sugar. Count intracellular anomers
separately to preserve GALM exchange.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_gba3 import galactose
from runs.contributions.l10_galm import beta
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntestinalGalactose(Component):
    source = (
        "Assume equal affinity of both anomers and equal effective "
        "volumes. Use symmetric uniport without glucose competition "
        "and illustrative 1/T saturated turnover as for GLUT9."
    )
    carrier: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(85.5 * U, within=(0.001, 1000))
    _rate = turnover * carrier / (km + alpha + beta + bath)
    export_a = cycle(rate=_rate * alpha, per_cycle=[move(1, alpha, bath)], publish_extent=True)
    export_b = cycle(rate=_rate * beta, per_cycle=[move(1, beta, bath)], publish_extent=True)
    return_a = cycle(rate=_rate * bath / 3, per_cycle=[move(1, bath, alpha)], publish_extent=True)
    return_b = cycle(rate=_rate * bath * 2 / 3, per_cycle=[move(1, bath, beta)], publish_extent=True)


carrier = cell.stock(cytosol, "basolateral_glut2", U)
bath = cell.stock(cytosol, "interstitial_galactose", U)
route = IntestinalGalactose(carrier=carrier, alpha=galactose, beta=beta, bath=bath)
parts: tuple[Component, ...] = (
    route, Access(pool=beta).named("beta_galactose_access"),
    synthesis(carrier, 0 * U / T, source="Optional enterocyte pulse without further insertion."),
    degradation(carrier, 0.1 / T, source="Borrow SGLT1 10 T membrane residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, bath: 0 * U}
