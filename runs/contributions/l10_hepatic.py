"""Optional hepatic glycogen extension with reversible GYG2 sequestration.

R03 CPX-26494 gives O15488(4) and P54840(4) by paralogy (ECO:0005546).
Count GYG2 and GYS2 in matched four-chain sets, not elementary association
steps. doi:10.1038/s41467-025-61862-3 reports low GYG2 autoglucosylation
and association with inactive glycogen synthase in a human cell study
including derived hepatocytes. Hypothesize that this bias also applies to
GYS2. Treat bound sets as inactive, with reactivation on release. Collapse
phosphorylation into the exchange rates. Do not assume every GYG2 primes.

For a hepatic comparison supply free GYS2 and GYG2 sets and a UDP-glucose
pulse. Hold the existing GYS1 background constant. GYS2 can extend existing
ends, including those primed earlier. Use the same illustrative donor law
as GYS1, without claiming matched kinetics. Newly added residues feed the
same glycogen pool and released UDP can draw cytosolic ATP via l02_glycan.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l02_glycan import udp
from runs.contributions.l10_glycogen import GlycogenExtension, glycogen, udp_glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HepaticPartition(Component):
    source = (
        "CPX-26494 roster and human glycogenin study above. Closed cohort of "
        "mature sets during one donor pulse, ignoring replacement. Assume "
        "capture faster than release at unit GYG2, with mean residence 4 T."
    )
    synthase: Stock = reads_amount(U)
    glycogenin: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    capture = cycle(
        rate=binding * glycogenin * synthase,
        per_cycle=[spend(1, glycogenin), spend(1, synthase), form(1, inactive)],
    )
    free = cycle(
        rate=release * inactive,
        per_cycle=[spend(1, inactive), form(1, glycogenin), form(1, synthase)],
    )


class UDPGlucoseAccess(Component):
    source = "Proportional donor access up to one pool per T, synthetic."
    donor: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    sharing = share(donor, capacity=ceiling * donor, grant=proportional)


gys2 = cell.stock(cytosol, "active_gys2_sets", U)
gyg2 = cell.stock(cytosol, "free_gyg2_sets", U)
bound = cell.stock(cytosol, "inactive_gyg2_gys2_sets", U)
partition = HepaticPartition(synthase=gys2, glycogenin=gyg2, inactive=bound)
access = UDPGlucoseAccess(donor=udp_glucose)
extension = GlycogenExtension(
    active=gys2, donor=udp_glucose, residues=glycogen, released=udp,
).named("hepatic_gys2")
parts: tuple[Component, ...] = (partition, access, extension)
# No hepatic cohort selected by default. Unknown expression is not inferred.
start: dict[Stock, Quantity] = {gys2: 0 * U, gyg2: 0 * U, bound: 0 * U}
