"""Q5EBL8 PDZD11. The adaptor that locks surface ADAM10 at
PLEKHA7-positive adherens junctions.

PMID 30463011 (Shah et al., Cell Rep 2018, human epithelial cells):
PLEKHA7 binds PDZD11, PDZD11 binds the tail of Tspan33, and Tspan33
carries ADAM10, so ADAM10 is docked and held at the zonula adherens
only when both PLEKHA7 and PDZD11 are present. Only this ordinary
junctional docking is used here. PDZD11 is broadly expressed, so a
standing supply is assumed. Docking needs the junctional PLEKHA7 of
l01_camsap3, which exists only in the supplied epithelial context.

Limiting subunit: PDZD11 on PLEKHA7. Changed amount: each locked
unit removes one ADAM10 from the mobile surface pool of l05_mir449,
which TSPAN14, TSPAN15, Notch processing and cadherin shedding share.
At fixed PLEKHA7 and ADAM10 vary PDZD11 supply and compare mobile
ADAM10 and NOTCH1 stub production. PDZD11 is conserved over free +
junctional + locked + loss, ADAM10 over mobile + every held form.

Absorbed or unresolved: Tspan33 is implicit and taken as not
limiting, one per locked ADAM10. PLEKHA7 is read as a site provider
and its occupancy is not subtracted, valid while junctional PDZD11
stays below PLEKHA7, so CAMSAP3 capture is untouched. Activity of
docked ADAM10 on junctional substrates is unknown and none is
assigned. Binding of PDZD11 to PMCA and ATP7A tails (PMID 12763866,
PMID 16051599) is not modeled. Rates are assumed model scales.
Hepatocyte total 4.45e5 copies per cell (PMID 35579278, EV2 Tab3 row
6130) is of record and does not set U. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_camsap3 import anchored, docked
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionDocking(Component):
    source = (
        "PMID 30463011, PLEKHA7 to PDZD11 contact. Both PLEKHA7 states "
        "of l01_camsap3 offer the site. Assumed 1/(U T) docking and "
        "2 T residence."
    )
    adaptor: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    junctional: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=binding * adaptor * (sites + anchored),
                 per_cycle=[move(1, adaptor, junctional)])
    undock = cycle(rate=release * junctional, per_cycle=[move(1, junctional, adaptor)])


class ProteaseLock(EffectorBinding):
    source = (
        "PMID 30463011. One ADAM10 with implicit Tspan33 per junctional "
        "PDZD11. Assumed 1/(U T) capture and 2 T residence."
    )


free, junctional, locked = stocks = tuple(
    cell.stock(cytosol, name, U)
    for name in ("free_pdzd11", "junctional_plekha7_pdzd11", "junctional_pdzd11_tspan33_adam10")
)
parts: tuple[Component, ...] = (
    JunctionDocking(adaptor=free, sites=docked, anchored=anchored,
                    junctional=junctional).named("l05_pdzd11_junction_docking"),
    ProteaseLock(site=junctional, free=adam10, bound=locked).named("l05_pdzd11_adam10_lock"),
    # Docking and loss draw on free PDZD11; undocking and locking on junctional.
    Access(pool=free).named("l05_free_pdzd11_access"),
    Access(pool=junctional).named("l05_junctional_pdzd11_access"),
    synthesis(free, 0.05 * U / T, source="Assumed standing supply balancing loss at 1 U. No Translation exists."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime, protected while docked."),
)
start: dict[Stock, Quantity] = {free: 1 * U, junctional: 0 * U, locked: 0 * U}
