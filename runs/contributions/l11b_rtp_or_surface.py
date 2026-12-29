"""RTP1S:RTP2 escorts an ER-retained odorant receptor to the surface and
returns, and the delivered receptor loads the shared G alpha olf pool.

R-HSA-9752980 (Reactome human release 99, in R-HSA-9752946 Expression and
translocation of olfactory receptors) is a BlackBoxEvent moving the
RTP1S:RTP2:underrepresented-OR complex from the ER membrane to the plasma
membrane, with RTP1 P59025 and RTP2 Q5QGT7 as input and output and REEP1
Q9H902 as regulation. Its reference PMID 31974307 (Ikegami et al., PNAS
2020;117:2957-67, large-scale surface-expression screen in heterologous
cells) is the source of "underrepresented": most odorant receptors show
little or no cell surface expression outside olfactory neurons because
they are retained in the ER, and that retention tracks structural
instability and divergence from residues conserved in other GPCRs.

Source and destination, and the opposing changes. The ER-retained
receptor pool falls as the surface pool rises, through the escorted and
COPII states in between. A second opposing pair sits in the shared COPII
budget: each receptor in transit holds one unit of
`copii_available_capacity` (l11_copii) and gives it back on uncoating, so
while this cargo is in flight the ~18 other export routes that draw on
that same capacity see less of it. The owner's allocation policy for
that capacity is added in l11_copii with this change; it had none, and
every draw on it was unbounded.

What limits the step, and what the recycled carrier does. The escort.
PMID 15550249 (Saito, Kubota, Roberts, Chi and Matsunami, Cell
2004;119:679-91, HEK293T) shows RTP1 and RTP2 associate with OR proteins
and promote functional surface expression, with weaker effect from
REEP1, and that these genes are expressed specifically in olfactory
neurons. PMID 22570474 (Wu, Pan, Chen, Matsunami and Zhuang, J Biol
Chem 2012;287:22287-94, HEK293T structure-function series) separates the
steps: the RTP1S N terminus is needed for ER exit of ORs, a middle region
for Golgi-to-membrane trafficking, and the C terminus appears to contact
the OR. Here one escort unit is one RTP1S:RTP2 pair, following the
Reactome complex; Saito 2004 shows RTP1 and RTP2 each suffice on their
own in HEK293T, so the obligate pair is the event's stoichiometry, not a
measured requirement. The pair binds the retained receptor reversibly,
rides the COPII route with it, and is released at the surface back to the
free pool, where the next receptor takes it. A finite escort pool is
therefore what caps delivery, and the comparison the code supports is
receptor supplied with and without escort: without it the receptor only
sits in the ER and is cleared, which is the heterologous-cell result.

What uses the delivered cargo. The surface receptor binds an external
odorant and, while occupied, exchanges GTP for GDP on the shared
`golf_gdp` pool that l01_adcy5 owns. Two existing components see this at
once: D1 dopamine coupling and the A2A/GAS2L2 route (l02_a2a_gas2l2)
compete for the same G alpha olf-GDP under its existing allocation, and
the `golf_gtp` the exchange produces is the `signal` that l01_adcy5's
StriatalCyclase converts into bulk cAMP. Golf-GTP hydrolysis stays with
l01_adcy5's reset, which owns it; no second reset is added here.
Compare cAMP and D1-driven Golf loading at matched odorant across
escort supply.

Quantities. Measured: none. The packet carries no abundance or half-life
rows for this event, and none could be transferred: RTP1 and RTP2 are
olfactory-neuron specific (PMID 15550249), so the primary human
hepatocyte proteomes used elsewhere in this cell would not contain them.
Borrowed: the 1/(U T) encounter and 2 T residence used for docking steps
across this cell, the l11_copii Budding rates for ER exit and transit,
its 0.5/T SurfaceDelivery dispatch for the last step, the l01_adcy5 D1
coupling and exchange hazards, and the 10 T surface lifetime that
l11_sec24c uses for delivered cargo. Assumed: the 0.1/T clearance of
unescorted ER receptor, the single escort pair per receptor, and that
the escort is fully released at the surface. That last one absorbs the
lipid-raft role PMID 22570474 gives surface RTP1S in OR activation: here
the delivered receptor signals without a retained escort, so any
escort-dependent gain in odorant response is folded into the exchange
rate. Implemented without execution on an illustrative U,T scale, and
conditional on the olfactory sensory neuron inputs below.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_adcy5 import activated, resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_copii import Budding, free as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EscortLoading(Component):
    source = (
        "PMID 22570474: the RTP1S C terminus may contact the OR, and "
        "its N terminus is required for ER exit, so the pair is taken "
        "to bind the retained receptor before export rather than at a "
        "later station. Borrow the 1/(U T) encounter and 2 T residence "
        "used for docking steps elsewhere in this cell; no association "
        "or dissociation constant is reported for this pair. One pair "
        "per receptor follows the Reactome complex. Retention itself "
        "is not modeled as a chaperone or ERAD reaction: the receptor "
        "simply cannot enter COPII until escorted, which is what the "
        "surface-expression screens of PMID 31974307 and PMID 15550249 "
        "show, without resolving the retention machinery."
    )
    receptor: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * escort,
                 per_cycle=[move(1, receptor, loaded), spend(1, escort)])
    leave = cycle(rate=off * loaded,
                  per_cycle=[move(1, loaded, receptor), form(1, escort)])


class CarrierRelease(Component):
    source = (
        "R-HSA-9752980 lists RTP1 and RTP2 as output as well as input, "
        "so the pair is not consumed. Insertion and escort release are "
        "lumped into one step at the 0.5/T dispatch that l11_copii "
        "SurfaceDelivery uses for post-Golgi arrival, since PMID "
        "22570474 separates a Golgi-to-membrane requirement from ER "
        "exit but gives no rate for either. The released pair returns "
        "to the ER-facing free pool, so escort abundance, not escort "
        "consumption, limits throughput."
    )
    arrived: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    dispatch = parameter(0.5 / T, nonnegative=True)
    expose = cycle(rate=dispatch * arrived,
                   per_cycle=[move(1, arrived, exposed), form(1, escort)], publish_extent=True)


class OdorantGolfExchange(Component):
    source = (
        "PMID 15550249: RTP-assisted ORs at the surface respond to "
        "odorants, read out in that work through the Golf-coupled cAMP "
        "route. Borrow the l01_adcy5 D1 coupling scheme and rates "
        "unchanged: effective one-site binding with 1 T residence and "
        "unit association and exchange hazards. The occupied receptor "
        "is a retained catalyst for exchange. No odorant identity, "
        "affinity or receptor-specific gain is claimed, and beta-gamma "
        "release is lumped into the shared pool. Golf-GTP hydrolysis "
        "belongs to the l01_adcy5 reset, which returns this same pool, "
        "so no second reset appears here."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * receptor * ligand,
                 per_cycle=[move(1, receptor, occupied), spend(1, ligand)])
    leave = cycle(rate=escape * occupied,
                  per_cycle=[move(1, occupied, receptor), form(1, ligand)])
    load = cycle(rate=exchange * occupied * resting * donor,
                 per_cycle=[move(1, resting, activated), move(1, donor, displaced)],
                 publish_extent=True)


# Each escorted, COPII and Golgi state holds one odorant receptor and one
# RTP1S:RTP2 pair; the COPII state also holds one unit of the shared coat
# capacity. Surface and occupied hold the receptor alone, the pair having
# returned. Odorant is an external pulse, outside the cell's material balance
# until it is bound.
retained, escort, escorted, held, outbound, golgi, surface, odorant, occupied = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_retained_odorant_receptor", "rtp1s_rtp2_pairs", "er_rtp_odorant_receptor",
        "copii_rtp_odorant_receptor", "outbound_rtp_odorant_receptor",
        "golgi_rtp_odorant_receptor", "surface_odorant_receptor",
        "outside_odorant", "odorant_bound_receptor",
    )
)
parts: tuple[Component, ...] = (
    # Escort binding competes with clearance on the retained receptor and on
    # the free pairs; export competes with escort release on the escorted
    # complex; odorant binding competes with surface loss.
    Access(pool=retained).named("l11b_retained_or_access"),
    Access(pool=escort).named("l11b_rtp_pair_access"),
    Access(pool=escorted).named("l11b_escorted_or_access"),
    Access(pool=surface).named("l11b_surface_or_access"),
    EscortLoading(receptor=retained, escort=escort, loaded=escorted).named("l11b_or_escort_loading"),
    Budding(cargo=escorted, capacity=coat, loaded=held, outbound=outbound,
            arrived=golgi).named("l11b_or_copii_export"),
    CarrierRelease(arrived=golgi, exposed=surface, escort=escort).named("l11b_or_carrier_release"),
    OdorantGolfExchange(receptor=surface, ligand=odorant, occupied=occupied, resting=resting,
                        activated=activated, donor=gtp, displaced=gdp).named("l11b_or_golf_exchange"),
    synthesis(retained, 0 * U / T, source=(
        "Optional olfactory sensory neuron receptor supply. Zero by "
        "default: PMID 31974307 and PMID 15550249 both read surface "
        "expression out of a supplied receptor, and no transcription "
        "or translation of an OR gene is modeled in this cell.")),
    degradation(retained, 0.1 / T, source=(
        "Assumed 10 T clearance of receptor that never leaves the ER, "
        "lumping the disposal implied by the retention of PMID "
        "31974307 without naming an ERAD route. It is what makes "
        "unescorted supply end in no surface receptor rather than in "
        "an unbounded ER pool.")),
    synthesis(escort, 0 * U / T, source=(
        "Optional RTP1S:RTP2 supply. Zero by default because PMID "
        "15550249 finds these genes expressed specifically in "
        "olfactory neurons, so the reference cell carries none.")),
    degradation(escort, 0.05 / T, source=(
        "Assumed 20 T lifetime for the free pair, borrowed from the "
        "free-protein lifetimes used elsewhere in this cell. No "
        "measured RTP half-life was available.")),
    degradation(surface, 0.1 / T, source=(
        "Borrow the 10 T surface lifetime l11_sec24c uses for delivered "
        "cargo. Odorant-bound receptor is not retired separately.")),
)
# Empty by default on both conditional inputs and the odorant pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
