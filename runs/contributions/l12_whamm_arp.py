"""At fixed WHAMM supply vary Rab1A tubules. Compare shared Arp2/3
availability and daughter ACTB incorporation. A captured complex
moves from free to engaged. Existing branch growth consumes ACTB.
WHAMM remains available after each nucleation event.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l01_cdgap import Cdc42BranchRecruitment, arp, filament
from runs.contributions.l12_whamm import free


class WhammNucleation(Cdc42BranchRecruitment):
    source = (
        "PMID 18614018 mammalian WHAMM activates Arp2/3. PMID "
        "26823012 Rab1 recruitment suppresses nucleation. Take the "
        "limiting case of inactive Rab1-bound forms. Assume rapid "
        "activator release and low occupancy, borrowing the shared "
        "1/(U² T) encounter scale at available filament sides. "
        "Synthesis and turnover remain in l12_whamm."
    )


parts: tuple[Component, ...] = (
    WhammNucleation(signal=free, sides=filament, mobile=arp.free, bound=arp.bound),
)
start: dict[Stock, Quantity] = {}
