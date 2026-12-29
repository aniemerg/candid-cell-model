"""Competing NEDD8-conjugating enzymes with different cullin clients.

Q969M7 GO:0061654 (IEA 596128) and IPI 596118–9. PMID 19250909,
reconstituted E2–RING reactions and mammalian cell experiments support
preferential UBE2F–RBX2 pairing for CUL5. Limit the tracked cohort to
that route. Use the same finite activated NEDD8 as UBE2M. The two E2s
need not have identical cellular kinetics.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_ube2m as m
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CullinActivation(Component):
    source = (
        "PMC2725360. Assume one modification sufficient for a preassembled "
        "CUL5–RBX2 ligase. Count competent ligase before client selection. "
        "Borrow the illustrative 1/(U T) per-site transfer scale from "
        "l09_ube2m. Optional COP9 returns unmodified core."
    )
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(
        rate=transfer * loaded * nascent,
        per_cycle=[spend(1, loaded), spend(1, nascent), form(1, free), form(1, active)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "free_ube2f", U)
loaded = cell.stock(cytosol, "nedd8_ube2f", U)
nascent = cell.stock(cytosol, "unmodified_cul5_rbx2", U)
active = cell.stock(cytosol, "neddylated_cul5_rbx2", U)
charge = m.Charge(free=free, donor=m.donor, loaded=loaded).named("charge_ube2f")
transfer = CullinActivation(loaded=loaded, free=free, nascent=nascent, active=active)
retire = degradation(active, 0.1 / T, source="Assume 10 T assembled lifetime, attached NEDD8 exits.")
parts: tuple[Component, ...] = (
    charge, transfer, retire,
    Access(pool=m.donor).named("activated_nedd8_access"),
    Access(pool=free).named("ube2f_access"),
    synthesis(free, 0.025 * U / T, source="Assume replacement at 0.25 U idle UBE2F."),
    degradation(free, 0.1 / T, source="Borrow UBE2M idle lifetime. Loaded state protected."),
    synthesis(nascent, 0.05 * U / T, source="Match synthetic KEAP1 precursor input."),
)
# To the existing activated NEDD8 balance add loaded, active COP9-bound and cumulative
# retirement. The modest synthetic free E2 pool can recycle on excess CUL5.
start: dict[Stock, Quantity] = {
    free: 0.25 * U, loaded: 0 * U, nascent: 0.5 * U, active: 0 * U,
}
