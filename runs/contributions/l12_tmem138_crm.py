"""One intergenic element supplies both TMEM138 and TMEM216.

Q9NPI0 (UniProtKB 2026_04) TMEM138: vacuole membrane, multi-pass membrane
protein, cell projection / cilium; GO:0005929 located_in cilium (IDA,
PMID:22282472); GO:0060271 involved_in cilium assembly (IMP,
PMID:22282472); function lead "required for ciliogenesis".

PMID:22282472 is Lee et al., Science 2012; 335(6071):966-969,
doi:10.1126/science.1213506. What it establishes, and the reason this
module is a regulatory one rather than a binding one: TMEM138 and TMEM216
have no sequence homology, sit head-to-tail since a rearrangement at the
amphibian-to-reptile transition, and their expression is mediated by a
conserved element in the noncoding intergenic region; coordinated
expression matters for their interdependent role in vesicular transport to
primary cilia, and mutation of either gene gives phenotypically
indistinguishable Joubert syndrome. The record reports no TMEM138 binding
partner, no stoichiometry and no physical TMEM138-TMEM216 complex, so none
is coded here. The limiting site that is supported is the single shared
intergenic element, and occupancy of that one element is what sets how
much of each protein is available.

What changes over time: the free and the activator-occupied element, the
effective activator cohort, and the two product pools. What another
component sees: `available_tmem216`, declared by
runs.contributions.l08_tmem216, which had no source at all and so sat at
zero. Its ZoneAssembly route spends that pool to occupy Tectonic
transition-zone sites, and occupied sites raise the share of TULP3-loaded
cargo that passes into the cilium (l11_tulp3). Releasing the activator
from the element therefore lowers `tmem216_zone_sites` and, through it,
ciliary cargo passage, while raising it does the reverse. The TMEM138 arm
is tracked as an available pool with no consumer assigned: the vesicular
transport step it is required for has no partner in this record, and an
unassigned pool records that as unknown rather than as zero.

Measured here: nothing. Borrowed: the 1/(U T) encounter and 2 T residence
used for every other reversible occupancy in this cell. Assumed: the
activator itself, since the paper identifies the element and its
conservation, not the trans-acting factor that reads it; equal output per
occupied element for the two genes, since coordinated expression is
reported without a ratio; and a 1 U element, which stands for the locus as
one unit rather than two alleles.

Implemented and parse-checked only. Not imported, compiled or exercised in
a run, so nothing here is demonstrated behavior.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount,
    spend,
)
from runs.contributions.l08_tmem216 import mobile as tmem216
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SharedModule(Component):
    source = (
        "PMID:22282472 gives a conserved intergenic regulatory element "
        "driving both genes, with no rate, no factor identity and no "
        "relative output. Borrow 1/(U T) encounter and 2 T residence from "
        "the other reversible occupancies in this cell, so the split "
        "between free and active element follows the activator amount. "
        "Output is assumed equal for the two genes at 0.25 U/T per "
        "occupied element, which with the matched 0.25/T losses below "
        "holds each product near a 1 U reference; the absolute level is "
        "illustrative and the informative part is how both products move "
        "together when the element is occupied or vacated. The element is "
        "retained throughout: free plus active element is conserved, and "
        "transcription, splicing, translation and membrane insertion are "
        "all absorbed into one output rate per occupied element."
    )
    activator: Stock = reads_amount(U)
    element: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    output = parameter(0.25 / T, nonnegative=True)
    occupy = cycle(
        rate=binding * activator * element,
        per_cycle=[spend(1, activator), move(1, element, active)], publish_extent=True,
    )
    vacate = cycle(
        rate=off * active,
        per_cycle=[move(1, active, element), form(1, activator)],
    )
    # Production is driven by the occupied element and leaves it in place,
    # so this is not an effective synthesis bound to a stock: the amount
    # made per T changes with occupancy.
    make_first = flow(source=external("implicit_protein_supply"), target=first,
                      rate=output * active, publish_total=True)
    make_second = flow(source=external("implicit_protein_supply"), target=second,
                       rate=output * active, publish_total=True)


element = cell.stock(nucleus, "tmem138_tmem216_intergenic_crm", U)
active = cell.stock(nucleus, "activated_tmem_intergenic_crm", U)
activator = cell.stock(nucleus, "tmem_crm_activator", U)
tmem138 = cell.stock(cytosol, "available_tmem138", U)
# The factor that reads the element is not named in the record, so this
# cohort is an effective stand-in with one supply and one loss, both owned
# here. Assumed, replaceable by a named factor with its own expression.
activator_supply = synthesis(
    activator, 0.25 * U / T,
    source="Assumed effective supply of the unidentified factor that occupies the element.",
)
activator_loss = degradation(
    activator, 0.25 / T,
    source="Assumed first-order loss of that factor. The 4 T lifetime is not a measurement.",
)
# One owner for each product's retirement. TMEM216 keeps its declaration,
# its starting amount and its one access policy in l08_tmem216; only the
# loss is added here, next to the source that makes the pool finite rather
# than monotonically rising. Both lifetimes are assumed, not measured, and
# membrane-inserted protein in an occupied zone site is outside the loss.
tmem138_loss = degradation(
    tmem138, 0.25 / T,
    source="Assumed first-order loss of available TMEM138. The 4 T lifetime is not a measurement.",
)
tmem216_loss = degradation(
    tmem216, 0.25 / T,
    source="Assumed first-order loss of available TMEM216, matched to TMEM138 for comparison.",
)
locus = SharedModule(activator=activator, element=element, active=active, first=tmem138,
                     second=tmem216).named("l12_tmem_intergenic_module")
# Occupancy and the activator loss both draw on the activator cohort, so it
# carries the one proportional allocation policy, declared here with the
# stock.
parts: tuple[Component, ...] = (
    locus, activator_supply, activator_loss, tmem138_loss, tmem216_loss,
    Access(pool=activator).named("l12_tmem_crm_activator_access"),
)
# Compare tmem216_zone_sites and TULP3 passage with the activator supply on
# and off at a fixed Tectonic site cohort. One element unit per locus; each
# active element holds one activator.
start: dict[Stock, Quantity] = {
    element: 1 * U, active: 0 * U, activator: 1 * U, tmem138: 0 * U,
}
