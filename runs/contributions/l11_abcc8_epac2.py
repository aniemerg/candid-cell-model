"""cAMP-bound EPAC2 docks on the SUR1 subunit of the closed KATP channel.

Which step depends on the assembly, and what competition does: the complex
takes cAMP-bound EPAC2 out of the pool that l11_epac2 uses to load RAP1A
with GTP, so the RAP1A exchange and its KRIT1 readout fall while EPAC2 is
held on the channel, and rise again when it is released. On the other side
the closed KATP channel pool of l11_abcc8 is occupied, so the same channels
are counted in both subunit totals and are not available as bare channels
while EPAC2 sits on them. Only the cAMP-bound form docks, which keeps the
whole assembly conditional on the cAMP level that l06_adrb1 supplies.

Both partners are conserved: docking moves one stimulated EPAC2 and one
closed channel into the complex, release returns both unchanged, and
nothing is consumed. Each complex therefore holds the channel's four SUR1
and four Kir6.2 subunits together with one EPAC2 and its one cAMP.

Evidence, units and context (U is the model's unit amount, T its unit time):
  * CORUM-10982, the ABCC8-RAPGEF4 complex, with PMID
    14660679 and GO:0050796 regulation of insulin secretion. The assembly
    itself and its place in cAMP-dependent, PKA-independent potentiation of
    insulin granule exocytosis are MEASURED there and in the earlier
    cAMP-GEFII work on SUR1 binding. Stoichiometry is read as one EPAC2 per
    channel, which is the simplest reading of a regulatory-subunit contact
    and is ASSUMED: the entry fixes the partners, not the ratio.
  * The exocytic output is deliberately not modeled. This cell declares no
    insulin granule, no docked-granule pool and no beta-cell secretory
    step, so an exocytosis rate here would be a disconnected claim. What is
    modeled is the connected part: which pools the assembly takes its
    subunits from and which existing reaction loses them. A granule pool,
    with one owner, is what this module should feed next.
  * Channel state: the closed pool is used as the docking partner because
    it is the resting state this cell seeds and the one with subunits to
    spare. The contact is through SUR1 and is not known to require a
    particular gate, so this choice ABSORBS any gating dependence; it also
    means that, as written, docking does not itself open or close anything.
    No gating rate, conductance or potassium flux is touched here, and no
    sulfonylurea or any other drug is represented.
  * Rates: ASSUMED 1/(U T) association and 0.5/T release, BORROWED from the
    l11_relch tether scales, giving a 2 T mean residence on the channel.
    No affinity or residence time is reported for this interaction, so both
    are replaceable; they set how much EPAC2 is withheld from RAP1A at a
    given cAMP level, which is the quantity to measure against.
  * Ownership: l11_epac2 owns the EPAC2 states, their cAMP loading and their
    access policies; l11_abcc8 owns the channel states, their subunit
    accounting and their ATP occupancy. This module declares only the
    complex and adds no supply, loss or policy for anything it imports. The
    stimulated EPAC2 pool now has a second draw, next to its own exchange
    route; a `share` policy for it, if contention matters, belongs to its
    owner. No copy number or half-life is supplied with this entry, so no
    amount is set here and the complex starts empty.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_abcc8 import closed
from runs.contributions.l11_epac2 import stimulated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChannelDocking(Component):
    """Reversible 1:1 docking of cAMP-bound EPAC2 on a closed KATP channel.

    Both partners are spent into the complex and both come back out, so the
    contact withholds them without destroying either. Unstimulated EPAC2 is
    not an input, which is where the cAMP dependence lives.
    """
    source = __doc__
    sensor: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=association * sensor * channel,
                 per_cycle=[spend(1, sensor), move(1, channel, complexed)],
                 publish_extent=True)
    undock = cycle(rate=release * complexed,
                   per_cycle=[move(1, complexed, channel), form(1, sensor)],
                   publish_extent=True)


complexed = cell.stock(cytosol, "surface_sur1_kir62_closed_epac2", U)
parts: tuple[Component, ...] = (
    ChannelDocking(sensor=stimulated, channel=closed, complexed=complexed).named("l11_abcc8_epac2_docking"),
)
# The complex starts empty, so it appears only once cAMP has stimulated
# EPAC2 and closed channels are present to dock on.
start: dict[Stock, Quantity] = {complexed: 0 * U}
