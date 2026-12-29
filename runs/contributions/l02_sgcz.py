"""R-HSA-9913293 and R-HSA-9913330. Select a smooth muscle
beta-delta-zeta-epsilon membrane quartet. Treat zeta as an
alternative to gamma for this cohort. Do not infer a fifth subunit
or universal tissue composition. Assume the same SSPN competence
as the gamma cohort upon Golgi arrival. With limited epsilon,
zeta recruitment can hold beta-delta away from gamma export.
Each exported unit retains one of each chain. Track identity up to
Golgi arrival, then pool equivalent sites as in l02_sgce.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_sgc import core
from runs.contributions.l02_sgce import epsilon, quartet
from runs.contributions.l02_rpn1 import RibophorinAssembly
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZetaSarcoglycan(RibophorinAssembly):
    source = (
        "Assume sequential ER encounters, zeta then epsilon, at "
        "1/(U T) as for gamma. Pool only intact quartets after COPII."
    )


zeta, trio, assembled, loaded, outbound = states = tuple(cell.stock(cytosol, label, U) for label in (
    "er_sgcz", "er_sgc_bdz", "er_sgc_bdze", "copii_sgc_bdze", "outbound_sgc_bdze",
))
parts: tuple[Component, ...] = (
    Access(pool=core).named("sgc_gamma_zeta_choice"),
    Access(pool=epsilon).named("sgce_trio_choice"),
    Access(pool=zeta).named("sgcz_access"),
    ZetaSarcoglycan(core=core, dc2=zeta, intermediate=trio, kcp2=epsilon, complete=assembled),
    Budding(cargo=assembled, capacity=free, loaded=loaded, outbound=outbound,
            arrived=quartet).named("zeta_sarcoglycan_export"),
    synthesis(zeta, 0 * U / T, source="Optional smooth muscle ER input."),
    degradation(zeta, 0.05 / T, source="Assume 20 T lifetime for unassembled membrane subunit."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
