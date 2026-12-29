"""Competing NEDD8-conjugating enzymes with different cullin clients.

Q969M7 GO:0061654 (IEA 596128) and IPI 596118–9. PMID 19250909,
reconstituted E2–RING reactions and mammalian cell experiments support
preferential UBE2F–RBX2 pairing for CUL5. CUL9 also uses this E2
in l09_cul9. Use the same finite activated NEDD8 as UBE2M. The two E2s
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
    # R-HSA-8952039, PMID 19250909. One NEDD8:AcM-UBE2F per
    # CUL5-RBX2. Assume equal escape and commitment at 1/T and
    # double the encounter rate to match prior dilute net transfer.
    # Assisted recruitment remains separate in l09_cul5_assisted.
    docked: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * loaded * nascent,
                 per_cycle=[spend(1, loaded), spend(1, nascent), form(1, docked)])
    escape = cycle(rate=off * docked,
                   per_cycle=[spend(1, docked), form(1, loaded), form(1, nascent)])
    activate = cycle(
        rate=transfer * docked,
        per_cycle=[spend(1, docked), form(1, free), form(1, active)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "free_ube2f", U)
loaded = cell.stock(cytosol, "nedd8_ube2f", U)
nascent = cell.stock(cytosol, "unmodified_cul5_rbx2", U)
active = cell.stock(cytosol, "neddylated_cul5_rbx2", U)
# Charging UBE2F moved to l10b_e1_ube2f, which gates it on the second
# NEDD8 in the E1 adenylation site (R-HSA-8951766, PMID 17220875). The
# lumped one-step charge that used to sit here let a free E2 take NEDD8
# from any occupied E1 site, which the structures rule out. That module
# imports the free and loaded stocks declared below; nothing is imported
# back from it, so the one owner of this process now lives there.
docked = cell.stock(cytosol, "ac_ube2f_nedd8_on_cul5_rbx2", U)
transfer = CullinActivation(docked=docked, loaded=loaded, free=free, nascent=nascent, active=active)
retire = degradation(active, 0.1 / T, source="Assume 10 T assembled lifetime, attached NEDD8 exits.")
parts: tuple[Component, ...] = (
    transfer, retire, Access(pool=docked).named("ube2f_cul5_access"),
    Access(pool=m.donor).named("activated_nedd8_access"),
    Access(pool=free).named("ube2f_access"),
    synthesis(free, 0.025 * U / T, source="Assume replacement at 0.25 U idle UBE2F."),
    degradation(free, 0.1 / T, source="Borrow UBE2M idle lifetime. Loaded state protected."),
    synthesis(nascent, 0.05 * U / T, source="Match synthetic KEAP1 precursor input."),
)
# To the existing activated NEDD8 balance add loaded, docked, active COP9-bound and cumulative
# retirement. The modest synthetic free E2 pool can recycle on excess CUL5.
start: dict[Stock, Quantity] = {
    docked: 0 * U, free: 0.25 * U, loaded: 0 * U, nascent: 0.5 * U, active: 0 * U,
}
