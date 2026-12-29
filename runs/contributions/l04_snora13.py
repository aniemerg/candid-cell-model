"""R-HSA-6790905, human SNORA13-dependent 18S U1248 (PMID 38981482).

Resolve an optional unmodified precursor cohort separate from
l05_emg1's premodified input. The active H/ACA particle represents
SNORA13 with DKC1, GAR1, NHP2 and NOP10, counting functional guide
units rather than individual protein copies. U to pseudouridine is
an isomerization with no SAM or ATP use. Only the pseudouridine form
enters EMG1 methylation. Its product joins the ordinary TSR3 pathway.
Either substrate may instead proceed to the existing WBSCR22 window,
dropping the U1248 label. This models incomplete occupancy without
requiring methylation for subunit maturation. Count one 18S per state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l04_wbscr22 as late, l05_emg1 as writer
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class GuideIsomerization(Component):
    source = (
        "Assume 1 T mean guide reaction at unit enzyme competing with "
        "1 T basal transit. Use the existing EMG1 enzyme and donor model. "
        "No conversion of hepatocyte DKC1 half-lives into guide lifetime."
    )
    enzyme: Stock = reads_amount(U)
    uridine: Stock = reads_amount(U)
    pseudo: Stock = reads_amount(U)
    methylase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    bypass: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    isomerize = flow(source=uridine, target=pseudo, rate=activity * enzyme * uridine, publish_total=True)
    methylate = cycle(
        rate=writer.emg1.activity * methylase * pseudo * donor,
        per_cycle=[move(1, pseudo, marked), move(1, donor, spent)], publish_extent=True,
    )
    skip = flow(source=uridine, target=bypass, rate=writer.emg1.transit * uridine)
    skip_methyl = flow(source=pseudo, target=bypass, rate=writer.emg1.transit * pseudo)


active = cell.stock(nucleus, "active_snora13_dkc1", U)
uridine = cell.stock(nucleus, "snora13_pre40s_u1248", U)
pseudo = cell.stock(nucleus, "snora13_pre40s_psi1248", U)
parts: tuple[Component, ...] = (
    Access(pool=uridine).named("u1248_access"),
    Access(pool=pseudo).named("psi1248_access"),
    GuideIsomerization(enzyme=active, uridine=uridine, pseudo=pseudo, methylase=writer.active,
                       marked=writer.modified, donor=writer.sam, spent=writer.sah, bypass=late.waiting),
    synthesis(active, 0.1 * U / T, source="Assume unit assembled guide supply at steady state."),
    degradation(active, 0.1 / T, source="Borrow 10 T EMG1 lifetime for functional guide."),
)
start: dict[Stock, Quantity] = {active: 1 * U, uridine: 0 * U, pseudo: 0 * U}
