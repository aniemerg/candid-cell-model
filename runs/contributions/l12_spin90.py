"""R03 Q9NZQ3 GO:0071933. PMID 30322896, SPIN90-Arp2/3 structure and
nucleation assays: the binding surface overlaps the filament interface.
Permit linear nucleation without a mother filament, unlike WASH recruitment.
DAB2-positive pits proxy endocytic opportunity, with no direct interaction
assumed. Arp2/3 and ACTB access remain allocated by l01_arp.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l01_arp as arp
from runs.contributions.destinations import filament
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class LinearPriming(Component):
    source = (
        "Borrow basal Arp2/3 side-binding rates at unit pit and SPIN90 "
        "availability, with one reusable complex per adaptor. Borrow branch "
        "growth rate per engaged unit for initial extension. Nucleation lag, "
        "size distribution and nucleotide chemistry implicit."
    )
    opportunity: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    capture = parameter(0.7 / (U * U * T), nonnegative=True)
    release = parameter(0.3 / T, nonnegative=True)
    growth = parameter(0.5 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * opportunity * adaptor * mobile,
                    per_cycle=[spend(1, mobile), spend(1, adaptor), form(1, engaged)])
    recycle = cycle(rate=release * engaged,
                    per_cycle=[spend(1, engaged), form(1, mobile), form(1, adaptor)])
    extend = flow(source=monomer, target=polymer, rate=growth * engaged * monomer, publish_total=True)


available = cell.stock(cytosol, "spin90_available", U)
engaged = cell.stock(cytosol, "spin90_arp23", U)
priming = LinearPriming(opportunity=pit, adaptor=available, mobile=arp.free, engaged=engaged,
                        monomer=actb_protein, polymer=filament)
parts: tuple[Component, ...] = (priming,)
# Add 1 U adaptor in the Arp2/3 pulse. Include engaged in both protein balances.
start: dict[Stock, Quantity] = {available: 0 * U, engaged: 0 * U}
