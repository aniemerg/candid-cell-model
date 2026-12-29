"""PCM1 satellites carry soluble C-Nap1 to the mature CEP135 platform, so
losing satellites costs the anchor a delivery route.

The step behind the signed edge. The edge establishes nothing, so the one
cited record was read. Measured, Hames 2005 Mol Biol Cell 16:1711 (PMID
15659651, human adult cells, FRAP and depletion): cytoplasmic NEK2
particles partly colocalize with PCM-1-containing centriolar satellites,
and depleting PCM-1 interferes both with NEK2 recruitment to the
centrosome and with the recruitment of its substrate, C-Nap1. That
second clause is the positive effect of PCM1 on CEP250, and the
physiological step behind it is satellite-borne delivery.

What is new. runs.contributions.l02_cep135_cep250 docks soluble C-Nap1
straight onto an unmasked mature CEP135 contact, and
runs.contributions.l01_cep250 then has NEK2 mark it twice and release
it. Neither route passes through a satellite, so PCM1 had no effect on
the anchor at all. This module adds the satellite route beside the
direct one. Depletion should then interfere with recruitment rather
than abolish it, which is what the record reports: the direct route
still runs when satellites are gone.

What changes over time: a pericentriolar PCM1 satellite site takes up
one soluble C-Nap1, reversibly, and hands it to an unmasked mature
CEP135 contact, getting its site back.

What another component sees, by stock:

* runs.contributions.l12_c2cd3_capture owns the pericentriolar PCM1
  satellite sites and runs.contributions.l06_pcm1_supply owns their
  supply and loss. A site holding C-Nap1 is a site unavailable to every
  other satellite cargo drawing on the same pool, among them C2CD3,
  CEP290, BBS4, CSTPP1, CEP72, CEP20, DZIP1, PCNT and CFAP53. The site
  is returned on handoff, so the route recycles rather than consuming
  satellites.
* runs.contributions.l02_cep135_cep250 owns soluble C-Nap1. This is a
  third draw on it beside direct docking and its own loss, so that file
  now carries the finite share policy it needs.
* runs.contributions.l01_cep250 owns the unmasked mature CEP135 contact
  and the anchored state. Satellite handoff forms the same anchored
  state as direct docking, so everything downstream follows unchanged:
  more anchor means more substrate for the two NEK2 marks there and
  more released doubly phosphorylated C-Nap1, which is what that
  module compares against LRRC45 release in
  runs.contributions.l12_lrrc45. That file now carries the policy its
  contact pool needs, since handoff is its second consumer.

The NEK2 half of the same record, not built here. PCM-1 depletion also
interferes with NEK2's own recruitment, and the NEK2 particles are what
colocalize with satellites. Modelling that would mean splitting
runs.contributions.l07_nek2's kinase pool into a free and a centrosomal
form and rewiring l01_cep250 and l12_lrrc45 to read the centrosomal one,
which changes two other owners' rates rather than adding to them. It is
named rather than done, and it is the obvious next step here. As a
result this module carries only the substrate arm, so it understates
how much PCM-1 loss would cost the anchor.

Known gap, not fixed here. The pericentriolar satellite site pool has
about ten consumers across the cell and no allocation policy of its
own. This module adds one more. Giving it a policy belongs to its owner
and would change every cargo module at once, so it is named.

Conditional on the relevant state: nothing runs without satellite
sites, soluble C-Nap1 and an unmasked mature CEP135 contact. The last
two are conditional cohorts their owners leave at zero, and satellite
sites exist only once l06_pcm1_supply's PCM1 clusters, which itself
needs polymer and free dynactin. The record is from interphase human
cells approaching G2/M; no cell-cycle gate is added, because this cell
has none and l01_cep250 already states that it leaves reset outside
mitotic entry.

Suggested comparison, once runs are enabled again: with soluble C-Nap1
and mature contacts supplied, compare the anchor, the two NEK2-marked
states and released C-Nap1 with satellite sites present and with PCM1
supply switched off; the difference is this route's contribution.
Borrowed context, not used to set a rate: PCM1 half-lives of 31.533 and
28.771 h in non-dividing primary human hepatocytes (Mathieson 2018,
PMID 29449567, Data 2 row 3286). l06_pcm1_supply already owns PCM1 loss
and explains why those hours are not mapped to T, so no second loss is
added from here.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cep250 import exposed, tether
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_cep135_cep250 import soluble
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_c2cd3_capture import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteLoading(SkaPairing):
    """One soluble C-Nap1 per pericentriolar satellite site."""

    source = (
        "Reuses l01_ska2.SkaPairing unchanged, the same class "
        "l02_cep135_cep250 reuses for direct docking, so loading a "
        "satellite and docking a platform run on the same 1/(U T) "
        "encounter. Residence is left at that class's 0.5/T, a 2 T "
        "dwell, rather than the 20 T anchor residence l02_cep135_cep250 "
        "chose, because a satellite is the mobile carrier and the "
        "anchor is the stable end state; the record measures neither. "
        "Measured, PMID 15659651: PCM-1 depletion interferes with "
        "C-Nap1 recruitment to the centrosome. Direction only, from a "
        "depletion experiment, so no affinity, stoichiometry or rate "
        "is taken. Assumed: one C-Nap1 per satellite site, the "
        "one-cargo-per-site convention every satellite module in this "
        "cell uses; a site in this cell is one cargo opportunity and "
        "not one PCM1 polypeptide, as l06_pcm1_supply states."
    )


class SatelliteHandoff(Component):
    """The carrier gives its C-Nap1 to the platform and keeps its site."""

    source = (
        "Assumed, as the mechanism the depletion result implies: the "
        "satellite-borne C-Nap1 reaches the same mature CEP135 contact "
        "that l02_cep135_cep250 docks directly, and the satellite site "
        "is released intact rather than consumed, so satellites "
        "catalyse delivery instead of being spent by it. The record "
        "shows dependence, not a handoff reaction, so this is the "
        "replaceable part. Borrowed: 1/(U T) handoff at unit inputs, "
        "matching both the direct docking encounter and the handoff "
        "scale l01_cep131_cep152 used for its own carrier route, so "
        "the two paths to the anchor differ by supply rather than by "
        "an assumed rate. What this leaves out: the microtubule and "
        "dynein-dependent transport the record attributes the "
        "long-range part of the movement to, which l06_pcm1_supply "
        "already conditions satellite clustering on, so it is not "
        "repeated per cargo here."
    )
    carrier: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    handoff = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(
        rate=handoff * carrier * platform,
        per_cycle=[move(1, platform, anchored), spend(1, carrier), form(1, site)],
        publish_extent=True,
    )


# Owned here: the loaded satellite only. The satellite sites stay with
# l12_c2cd3_capture and l06_pcm1_supply, soluble C-Nap1 with
# l02_cep135_cep250, the contact and anchor with l01_cep250. No
# synthesis or degradation is declared: C-Nap1 supply and loss belong to
# l02_cep135_cep250, PCM1's to l06_pcm1_supply, and that file already
# treats cargo-held sites as shielded until release, which this state
# follows. Zero is a stated starting condition, not an unknown.
held = cell.stock(cytosol, "pcm1_satellite_cep250", U)
parts: tuple[Component, ...] = (
    # Two components spend the loaded satellite, its own release and the
    # handoff, so it gets the one ceiling of its owner.
    Access(pool=held).named("l02b_pcm1_satellite_cep250_access"),
    SatelliteLoading(first=slots, second=soluble, pair=held).named("l02b_pcm1_cep250_loading"),
    SatelliteHandoff(carrier=held, platform=exposed, anchored=tether,
                     site=slots).named("l02b_pcm1_cep250_handoff"),
)
# One C-Nap1 is counted across the soluble pool, the loaded satellite,
# the anchor and every l01_cep250 state; one satellite site across the
# free pool and the loaded carrier.
start: dict[Stock, Quantity] = {held: 0 * U}
