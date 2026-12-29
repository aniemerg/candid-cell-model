"""Q9BPZ3, PMID 16804161. EDD/UBR5 competes with PABP for
Paip2 and favors its ubiquitination and proteasomal clearance.
Apply this to the optional CP pulse in l05_paip2. Its fixed-total
approximation holds when UBR5 and incoming PAIP2 are absent.
Use an effective encounter with free inhibitor only. The reported
8.8 micromolar peptide affinity does not establish a full protein
rate in U and T. Borrow 1/(U² T) from SPOP. One donor package
includes charging, HECT relay and chain extension per committed
client. Omit recycling of ubiquitin after processing.

With equal PAIP2 and CP, compare closure and free proteasome slots
as UBR5 arrives. Free, CP-bound, tagged, occupied and processed
PAIP2 together change by synthesis only. No parallel generic loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_turnover as p
from runs.contributions.l05_paip2 import free
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Paip2Tagging(Tagging):
    source = __doc__


active, tagged, occupied, products = (cell.stock(cytosol, name, U) for name in (
    "active_ubr5", "tagged_paip2", "proteasome_paip2", "paip2_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    Paip2Tagging(ligase=active, donor=donor, client=free, tagged=tagged),
    p.Access(pool=free).named("paip2_access"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_paip2"),
    p.Process(bound=occupied, free=p.free, products=products).named("process_paip2"),
    synthesis(free, 0 * U / T, source="Optional PAIP2 arrival during the CP pulse."),
    synthesis(active, 0 * U / T, source="Optional active cytosolic UBR5 arrival."),
    degradation(active, 0.1 / T, source="Illustrative 10 T mean lifetime as for SPOP."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, tagged, occupied, products)}
