"""R-HSA-173542. PMID 11158580 describes weaker evidence for
SMAD2 than SMAD1 and a requirement for higher Smurf2 abundance.
Represent a conditional cytosolic cohort and select unphosphorylated
SMAD2. Compare AIMP2-dependent FUBP1 disposal and SARA access.
One SMAD2 and SMURF2 in each complex. One Ub in charged complex
or modified client. Leave chain extension unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_fubp1 import smurf
from runs.contributions.l09_spop import CoreExchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l10_tgfbr1 import smad2
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmurfTwoExchange(CoreExchange):
    source = (
        "Assume free ligase returns to nucleus at 1/T. Compare "
        "0.5/T export versus nuclear confinement. Retain original "
        "nuclear supply and retirement."
    )


class SmurfTwoContact(InhibitorBinding):
    source = "Borrow SMAD7 docking 1/(U T), 0.5/T escape. No relative affinity inferred."


class SmadTwoTransfer(Component):
    source = (
        "Assume surrogate UBE2D loading at 1/(U T), then 1/T "
        "HECT transfer with immediate release as for SMURF1."
    )
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    thioester: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    charge = cycle(rate=loading * held * donor,
                   per_cycle=[move(1, held, thioester), move(1, donor, spent)])
    tag = cycle(rate=transfer * thioester,
                per_cycle=[move(1, thioester, tagged), form(1, ligase)], publish_extent=True)


ligase, held, thioester, tagged = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cytosolic_smurf2", "smad2_smurf2", "smad2_ub_smurf2", "ub_unphosphorylated_smad2",
))
parts: tuple[Component, ...] = (
    SmurfTwoExchange(cyt=ligase, nuc=smurf, exit_rate=0 / T),
    SmurfTwoContact(inhibitor=ligase, partner=smad2, bound=held),
    SmadTwoTransfer(held=held, donor=charged, spent=e2, thioester=thioester,
                    ligase=ligase, tagged=tagged),
    Access(pool=ligase).named("cytosolic_smurf2_access"),
    Access(pool=held).named("smad2_smurf2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
