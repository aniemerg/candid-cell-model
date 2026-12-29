"""Compare branch-linked ACTB incorporation with fixed SNX9 and WASL.

One enhanced site holds FCHSD1 and the existing membrane complex,
including PIP2. The original recruitment rate applies only to unbound
sites. Return the intact complex on dissociation. Restrict the effect
to this PI(4,5)P2 cohort and retain separate FCHSD2 action.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import destinations, l01_arp
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_snx9 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FchsdContact(SkaPairing):
    source = (
        "Q86WN1 PMID 23437151, mammalian FCHSD1 binding SNX9. Assume "
        "one available contact per assembled SNX9 unit with WASL present. "
        "Borrow pit association 1/(U T) and 2 T residence."
    )


class AssistedBranching(Component):
    source = (
        "PMID 23437151 in vitro polymerization enhancement. Assign "
        "a twofold gain to Arp recruitment as a scenario, keeping "
        "polymer growth and complex release unchanged."
    )
    enhanced: Stock = reads_amount(U)
    filament: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(2 / (U * U * T), nonnegative=True)
    recruit = flow(source=free, target=bound, rate=capture * enhanced * filament * free,
                   publish_total=True)


free = cell.stock(cytosol, "available_fchsd1", U)
enhanced = cell.stock(cytosol, "fchsd1_pip2_snx9_wasl", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("pit_snx9_wasl_access"),
    FchsdContact(first=free, second=active, pair=enhanced),
    AssistedBranching(enhanced=enhanced, filament=destinations.filament,
                      free=l01_arp.free, bound=l01_arp.bound),
)
start: dict[Stock, Quantity] = {free: 0 * U, enhanced: 0 * U}
