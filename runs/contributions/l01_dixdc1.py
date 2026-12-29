"""Q155Q3/O14641. DIX-dependent release of signaling-available DVL2.

PMID 21189423 proposes that Ccd1 breaks larger Dvl assemblies into
active oligomers. Restrict that direction to an optional preassembled
latent cohort. Count DVL2 subunit equivalents in accessible segments
and small assemblies. Avoid assigning a native punctum size. Assume
release of DIXDC1 before the shared DVL2 pool becomes accessible.

Replace part of direct DVL2 supply by equal latent equivalents.
At fixed total DVL2 vary DIXDC1 and compare PIP5K1B-dependent PIP2
supply and FZD4 pit capture. Count exposed intermediates once in both
balances. No inference of Wnt transcription rate or hepatocyte fraction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_dvl2 import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DixContact(TransContact):
    source = "One effective DIX contact per accessible DVL2 equivalent, 1/(U T) encounter, 2 T dwell."


class OligomerRelease(Component):
    source = "Assume 1 T remodeling and no renewed punctum formation in this pulse."
    complexed: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    mobilize = parameter(1 / T, nonnegative=True)
    release = cycle(rate=mobilize * complexed,
                    per_cycle=[move(1, complexed, ready), form(1, adaptor)], publish_extent=True)


latent, dixin, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "latent_dvl2_polymer_units", "available_dixdc1", "dixdc1_dvl2_polymer_contact",
))
parts: tuple[Component, ...] = (
    DixContact(receptor=dixin, sites=latent, occupied=held),
    OligomerRelease(complexed=held, adaptor=dixin, ready=free),
    Access(pool=held).named("dixdc1_dvl2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
