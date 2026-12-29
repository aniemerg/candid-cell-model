"""Q9GZU5 NYX (nyctalopin). The dendritic-tip anchor of TRPM1.

Pearring et al. 2011 (J Neurosci 31:10060; mouse retina and
expressed proteins): nyctalopin binds TRPM1, and TRPM1 is missing
from ON bipolar dendritic tips in nyctalopin-null retina although the
channel is still made. Cao et al. 2011 (PNAS 108:7905; mouse retina):
TRPM1 is found in complexes with nyctalopin in vivo. Loss of human
NYX causes complete congenital stationary night blindness
(PMID 11062471, the GO IMP source), the phenotype of a missing ON
bipolar response.

Recruited partner: one conducting surface TRPM1 (the l11_trpm1 pool)
per postsynaptic nyctalopin. Three consequences for other components.
Anchored channels are outside the 10 T surface loss of free channels,
so more of a given TRPM1 supply stays conducting. They still carry
calcium from the bath, by the l11_trpm1 entry law. And they are where
the mGluR6 cascade acts: anchored channels take Go beta-gamma
(l11_gnao1) and close, by the l11_grm6 pairing. That closure is on by
default for anchored channels only, because nyctalopin marks the ON
bipolar context that the l11_grm6 switch otherwise has to be set for.

Second step affected: the TRPM1 available to beta-gamma closure, and
with it the calcium entry that glutamate can switch off. Each
beta-gamma on an anchored channel is also absent from Go reassembly
and the other beta-gamma users.

Assumed: 1:1 stoichiometry, anchored channels conduct like free ones,
and nyctalopin itself has no catalytic or signaling activity (the IBA
receptor-activity term is not used). Nyctalopin starts absent with
zero supply, so the default cell is unchanged. Compare calcium
arrival with and without glutamate at equal TRPM1 across nyctalopin.
Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_grm6 import ChannelClosure, partner
from runs.contributions.l11_pkd1l3 import bath
from runs.contributions.l11_trpm1 import TrpmEntry, channels
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SynapticAnchor(SkaPairing):
    source = (
        "Q9GZU5, J Neurosci 31:10060. No affinity is reported. "
        "Assumed: 1/(U T) capture and a 10 T residence, equal to the "
        "free channel's surface lifetime, so one anchoring episode "
        "adds about one free lifetime at the surface."
    )


class AnchoredClosure(ChannelClosure):
    source = (
        "PMC3365217 TRPM1 inhibition by beta-gamma, as in l11_grm6. "
        "Borrowed: one dimer per channel, 1/(U T) contact, 2 T "
        "residence. The anchor stays on the closed channel."
    )


anchor, held, closed = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "dendritic_tip_nyx", "nyx_trpm1", "nyx_trpm1_beta_gamma",
    )
)
parts: tuple[Component, ...] = (
    SynapticAnchor(first=channels, second=anchor, pair=held, off=0.1 / T).named("l05b_nyx_trpm1_anchor"),
    TrpmEntry(channels=held, outside=bath, inside=calcium).named("l05b_nyx_trpm1_entry"),
    AnchoredClosure(first=held, second=partner, pair=closed).named("l05b_nyx_trpm1_closure"),
    Access(pool=anchor).named("l05b_nyx_access"),
    Access(pool=held).named("l05b_nyx_trpm1_access"),
    synthesis(anchor, 0 * U / T, source="Optional ON bipolar nyctalopin supply. No Translation makes it."),
    degradation(anchor, 0.05 / T, source="Assume 20 T lifetime of unoccupied nyctalopin."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
