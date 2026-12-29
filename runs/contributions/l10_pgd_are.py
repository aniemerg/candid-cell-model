"""R-HSA-9761828. At matched glucose 6-phosphate and NFE2L2,
compare 6-phosphogluconate clearance and NADPH across G6PD and PGD
element inputs. Reserve 0.001 U background weight per supplied
element. Each productive site holds one NFE2L2, MAFG and CREBBP.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l10_g6pd_bre import (
    ac, pt, n, p, pair, crebbp, RemodelerAccess, tx, tr,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class PgdSite(n.NqoSite):
    source = (
        "PMIDs 22789539 and 22965115, mammalian NRF2-MAFG promoter "
        "occupancy. Use existing acetylated dimer as an accessible "
        "cohort. PGD-specific acetylation requirement unproven. "
        "Transfer mouse CREBBP recruitment and assume G6PD-like "
        "1/(U T) contacts and 0.5/T release."
    )


class PgdOutput(n.NqoOutput):
    source = (
        "Borrow G6PD Pol II fraction and rapid processing. Use same "
        "up to twofold increase at 0.001 U message midpoint on the "
        "existing effective PGD supply, including translation and "
        "assembly. No change to catalytic turnover or protein loss."
    )


site, occupied, productive = (
    cell.stock(nucleus, name, U) for name in ("pgd_are", "pgd_nrf2_mafg", "pgd_nrf2_mafg_crebbp")
)
message = cell.stock(cytosol, "pgd_inducible_mrna", U)
inactive = cell.stock(cytosol, "pgd_inactive_mrna", U)
supply, = (item for item in p.parts if isinstance(item, pt.Synthesis) and item.protein.key == p.pgd.key)
parts: tuple[Component, ...] = (
    PgdSite(free=pair, vacant=site, bound=occupied, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=occupied).named("pgd_are_access"),
    n.NqoContact(reader=crebbp, free=occupied, bound=productive).named("pgd_crebbp"),
    PgdOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=productive, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("pgd_decay"),
    n.NqoSupply(supply=supply.produce, message=message).named("pgd_induction"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, productive, message, inactive)}
