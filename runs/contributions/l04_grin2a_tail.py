"""PMID 22727665, rodent hippocampal neurons. Transfer the
Gld2-dependent NR2A translation direction to a conditional human
neuronal GRIN2A cohort after CPEB1 activation and PARN release.
Use l05_cpeb1's final four transfers to represent crossing the
translation threshold, not total tail length. Each consumes one
ATP and yields PPi. Count one CPEB1 in held and loaded and one
TENT2 in loaded. A mature template can support repeated starts.
Assume rapid cotranslational ER delivery. Replace the equivalent
GluN2A pulse. Compare TENT2 amounts at fixed GluN1 supply for
HIF1A tail competition and assembled receptor delivery. Each
translated subunit goes to the ER pool before pairing.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l05_cpeb1 as tail, l03_grin1 as receptor, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DendriticExtension(tail.TailLicensing):
    source = "Borrow HIF1A unit encounter times and 2 T CPEB1 residence for the final four adenylates."


stored, held, loaded, message, inactive, busy = states = tuple(
    cell.stock(cytosol, "grin2a_" + suffix, U)
    for suffix in ("short_tail", "cpeb1", "cpeb1_tent2", "message", "inactive", "ribosomes")
)
parts: tuple[Component, ...] = (
    Access(pool=tail.cpeb).named("active_cpeb1_access"),
    Access(pool=held).named("grin2a_cpeb1_access"),
    DendriticExtension(cpeb=tail.cpeb, stored=stored, held=held, loaded=loaded, writer=tail.active,
                       message=message, atp=tail.atp_c, ppi=tail.ppi),
    tr.MessageDecay(message=message, inactive=inactive).named("grin2a_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=receptor.two).named("grin2a_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
