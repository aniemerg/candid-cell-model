"""R-HSA-9631068, PMID 21238931 and PMC5000059 support direct
HSC70 binding to late endosomal phosphatidylserine. Reuse the
presented GAPDH comparison substrate. During docking the same
complex cannot enter LAMP2A and the lipid cannot return via PDZD8.
R-HSA-9631065 permits inward budding after this reversible step.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lamp2a import presented
from runs.contributions.l11_vps4a import free, spent
from runs.contributions.l05_pdzd8 import late_ps
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalPresentation(Component):
    source = (
        "Assume one accessible PS equivalent per cargo-loaded HSPA8, "
        "without assigning a physical lipid footprint. Borrow LAMP2A "
        "encounter and escape scales of 1/(U T) and 0.5/T. Assume "
        "permissive chaperone state and no nucleotide exchange here."
    )
    complexed: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * complexed * lipid,
                 per_cycle=[move(1, complexed, held), spend(1, lipid)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, complexed), form(1, lipid)])


class InwardBudding(Component):
    source = (
        "PMID 21238931 supports ESCRT-I/III involvement. Assume "
        "ESCRT-I permissive and one ESCRT-III patch per event, "
        "borrowing 1/(U T) enclosure from l11_vps4a. Track the "
        "co-enclosed fraction only, with one GAPDH, HSPA8 and PS "
        "inside an intraluminal vesicle. No claim of complete "
        "proteolysis. VPS4A alone recycles the spent patch."
    )
    docked: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    used: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    enclose = cycle(rate=capture * available * docked,
                    per_cycle=[move(1, available, used), move(1, docked, internal)],
                    publish_extent=True)


internal = cell.stock(cytosol, "late_endosome_lumen_ilv_ps_hspa8_gapdh", U)
held = cell.stock(cytosol, "late_ps_hspa8_gapdh", U)
parts: tuple[Component, ...] = (
    EndosomalPresentation(complexed=presented, lipid=late_ps, held=held),
    InwardBudding(docked=held, available=free, used=spent, internal=internal),
    Access(pool=held).named("late_ps_hspa8_access"),
    Access(pool=free).named("escrt_iii_patch_access"),
    Access(pool=presented).named("hspa8_gapdh_access"),
    Access(pool=late_ps).named("late_ps_access"),
)
start: dict[Stock, Quantity] = {internal: 0 * U, held: 0 * U}
