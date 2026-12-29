"""An optional microsomal FATP2a route shares palmitate with ACSL1.

O14975 GO:0004467 IDA 29098. PMID 10198260 reports C16:0 activation
by human VLCS expressed in COS-1 cells. PMC3162428 distinguishes active
FATP2a from transport-capable FATP2b and favors longer chains. Restrict
to the cytosol-accessible fraction, excluding peroxisomal activation
and any new transport. Compare FATP2a supply with zero at fixed droplet
and CoA inputs. Follow FA2H use and CPT1 access to shared palmitoyl-CoA.
Each activation shifts one CoA into the thioester and ATP to AMP + PPi.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MicrosomalLigation(Component):
    source = (
        "Assume low-load kinetics and a secondary capacity of one quarter "
        "the ACSL1 rate at unit inputs. Relative C16 activity is uncertain."
    )
    active: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    coenzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * U * T), nonnegative=True)
    activate = cycle(
        rate=activity * active * acid * coenzyme * atp,
        per_cycle=[spend(1, acid), move(1, coenzyme, ester), move(1, atp, amp), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "microsomal_fatp2a", U)
reaction = MicrosomalLigation(active=active, acid=palmitate, coenzyme=coa, ester=acyl_c,
                              atp=atp_c, amp=amp, ppi=ppi)
supply = synthesis(active, 0 * U / T, source="Conditional supply in FATP2a-positive cells.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime, slow against C16 activation.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
