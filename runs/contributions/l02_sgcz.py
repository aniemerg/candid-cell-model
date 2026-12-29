"""R-HSA-9913292. Select SGCB:SGCD:SGCZ:SGCE. PMID 16635485
supports zeta substitution for gamma. PMID 16077941 discusses
alternative smooth muscle compositions. Follow a quartet only
for this cohort, with one delta and no gamma.

At matched SGCE and beta-delta core compare gamma use and Golgi
sarcospan recruitment across SGCZ inputs. Count one beta, delta
and zeta per trio through arrival, one epsilon per closed quartet.
Reuse the generic Golgi quartet, retaining chain identity through
delivery extent only. Assume equivalent access to SSPN.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_sgc import core
from runs.contributions.l02_sgce import epsilon, quartet
from runs.contributions.l09_asdurf import Complementation
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ZetaAssembly(Complementation):
    source = "Use gamma route ER order and 1 T unit assembly times on membrane-inserted chains."


zeta, trio, assembled, loaded, outbound = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_sgcz", "er_sgc_bdz", "er_sgc_bdze", "copii_sgc_bdze", "outbound_sgc_bdze",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=core).named("sgc_gamma_zeta_choice"),
    Access(pool=epsilon).named("sgce_trio_choice"),
    Access(pool=zeta).named("sgcz_assembly_access"),
    ZetaAssembly(subunit=zeta, partners=core, complete=trio).named("sgcz_incorporation"),
    ZetaAssembly(subunit=epsilon, partners=trio, complete=assembled).named("sgce_zeta_closure"),
    Budding(cargo=assembled, capacity=free, loaded=loaded, outbound=outbound,
            arrived=quartet).named("sgcz_export"),
    synthesis(zeta, 0 * U/T, source="Optional inserted zeta supply."),
    degradation(zeta, 0.05/T, source="Assume 20 T free chain residence before loss."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
