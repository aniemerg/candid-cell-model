"""Proteasomal loss of ubiquitinated DVL1, against chain removal that
returns it.

R-HSA-4641260 (Reactome human release 99, "Degradation of DVL",
BlackBoxEvent, event references PMID 14684739) names DVL1 (O14640) as
its input. l09_klhl12 already runs the CRL3-KLHL12 route for the
soluble DVL3 and DVL2 cohorts, through capture, tagging, delivery and
processing, but the paralogue this event names has no stock in the
cell at all. This element adds that cohort and its two fates. The
recognition evidence reused here is the one l09_klhl12 already cites
(doi:10.1038/ncb1381 for mammalian Dishevelled turnover by
CRL3-KLHL12, and PMC7333892 for structural recognition work carried
out on DVL1 itself, which is the paralogue in question); the event's
own reference was not consulted for a rate, and a BlackBoxEvent would
not supply one.

What another component sees. The cohort draws on three pools other
components already spend: active KLHL12 from l09_pef1, which the DVL2
and DVL3 cohorts of l09_klhl12 and the SEC31 coat arm also use, so
supplying DVL1 leaves less adaptor for them; the charged ubiquitin
packages of l09_fem1a; and the finite cytosolic proteasome capacity
of l09_turnover, handed back on completion.

The question's competition, and the released partners. Capture
returns the adaptor intact on escape or on transfer, so KLHL12 is a
catalyst here and not consumed. The tagged pool then has two fates:
delivery to the protease, which counts peptide material in parent
equivalents and returns the slot, and chain removal, which returns
DVL1 to the free pool where the Wnt scaffold could use it. How much
DVL1 a downstream consumer sees is set by the ratio of the two.

Values and what they absorb. DVL1 has no Translation in this cell, so
its supply is one effective rate standing in for transcription,
translation and folding together, borrowed from the idle-pool supply
l09_fem1a uses, with a first-order loss for every route not modelled
here. Both are assumed, not measured, and the cohort starts empty so
the default cell is unchanged. Ubiquitin carried into the protease is
not returned to the free pool, for the reason given in
l09b_smad3_proteasome: the shared Process component counts parent
equivalents only.

Implemented and not executed. No run, import or test was performed
for this change.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_klhl12 import DvlCapture
from runs.contributions.l09_pef1 import active
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TagRemoval(Component):
    """Deubiquitination of tagged DVL1, competing with destruction.

    Dishevelled ubiquitination is reversible, so the tagged pool is a
    branch point and not a one-way queue. No deubiquitinase is
    resolved for this cohort: CYLD acts on K63 chains on DVL, which
    are not the degradation tag modelled here, so no enzyme identity
    is claimed and `removal` is an effective first-order rate
    absorbing DUB abundance, affinity and chain length. 0.1 per T, a
    10 T mean residence of the tagged pool, matches the rate used for
    tagged SMAD3 in l09b_smad3_proteasome so the two cohorts can be
    compared on the same footing; it is assumed, not measured.
    Setting it to zero recovers the pure destruction case.
    """

    source = __doc__
    tagged: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    removal = parameter(0.1 / T, nonnegative=True)
    revert = flow(source=tagged, target=restored, rate=removal * tagged, publish_total=True)


dvl1, held, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_dvl1", "klhl12_dvl1", "tagged_dvl1", "proteasome_dvl1",
        "dvl1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    # Free DVL1 is drawn by capture here and by its own loss, and the tagged
    # pool by both fates, so both policies sit with the declarations above.
    Access(pool=dvl1).named("l09b_available_dvl1_access"),
    Access(pool=held).named("l09b_klhl12_dvl1_access"),
    Access(pool=tagged).named("l09b_tagged_dvl1_access"),
    synthesis(dvl1, 0 * U / T,
              source="Optional soluble DVL1 cohort, off by default. No DVL1 Translation "
                     "exists in this cell, so this one rate stands in for transcription, "
                     "translation and folding together."),
    degradation(dvl1, 0.1 / T,
                source="Borrow the 10 T free-protein lifetime this cell uses for idle "
                       "cytosolic cohorts, covering every loss route not modelled here."),
    DvlCapture(free=active, client=dvl1, complexed=held, donor=donor,
               tagged=tagged).named("l09b_capture_dvl1"),
    TagRemoval(tagged=tagged, restored=dvl1).named("l09b_dvl1_tag_removal"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09b_deliver_dvl1"),
    Process(bound=busy, free=free, products=products).named("l09b_process_dvl1"),
)
# Illustrative start: the whole DVL1 cohort is empty and its supply is zero,
# so this route is silent until DVL1 is supplied, exactly as the KLHL12
# adaptor itself starts optional. The shared adaptor, donor packages and
# proteasome capacity keep their starting amounts with their owners. Compare
# the peptide equivalents and the adaptor left for the DVL2 and DVL3 cohorts
# of l09_klhl12 across DVL1 supply, and with the removal rate at zero.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
