"""UPF3A core delivers UPF1 on an eligible post-termination message and releases the
UPF2-UPF3A pair.

Human Complex Portal CPX-26697 describes an inferred surveillance core with one UPF1,
one UPF2 and one UPF3A. Human UPF3 paralogs support overlapping RNA surveillance
functions and exon junction binding is dispensable for some messages (PMIDs 35451084 and
35451102). Human UPF1 and eRF3 association is supported by PMID 18256688. The order in
which a complete core could contribute UPF1 is unmeasured. Do not assume equal junction
binding by UPF3A and UPF3B.

Use only the supplied EJC-independent post-termination cohort. Share its existing
accessibility fraction for eRF3 encounters (Reactome R-HSA-927789). The core contributes
one UPF1. UPF2 and UPF3A stay together upon return to the existing protected pair. No
second UPF1, new RNA, EJC or termination cost is assigned.

Assume the pair leaves before SMG1C capture. The existing eRF3-UPF1-RNA encounter
retains all three participants and competes for SMG1C.

The encounter contains the three core proteins, one eRF3 and one RNA. Phosphorylation
still consumes ATP in the original surveillance step.

Each new intermediate starts empty. Existing protein, RNA and cofactor inputs retain
their original owners. Amounts U and times T are illustrative. Assume mass action with
the chosen encounter and handoff hazards at unit partners, and first-order escape. Rates
and encounter order are unmeasured. Access apportions simultaneous withdrawals subject
to its existing 2/T ceiling.
"""
from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import bl_cpx_26697 as core, l04_ejc_independent as independent
from runs.contributions import l04_smg1 as nmd, l04_surf as surf
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoreRecognition(Component):
    source = 'PMIDs 18256688 and 35451102. Assume the accessible fraction can use trimer-associated UPF1.'
    trimer: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=(independent.route.accessible * association * trimer * factor * rna),
        per_cycle=[
            spend(1, trimer), spend(1, factor), spend(1, rna), form(1, occupied),
        ],
        publish_extent=True,
    )
    release = parameter(1 / T, nonnegative=True)
    escape = cycle(
        rate=release * occupied,
        per_cycle=[
            spend(1, occupied), form(1, trimer), form(1, factor), form(1, rna),
        ],
    )


class CoreDelivery(Component):
    source = 'Assume release of UPF2 with UPF3A before kinase capture, retaining eRF3, UPF1 and RNA.'
    occupied: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    association = parameter(0.5 / T, nonnegative=True)
    transfer = cycle(
        rate=(association * occupied),
        per_cycle=[
            spend(1, occupied), form(1, protected), form(1, selected),
        ],
        publish_extent=True,
    )


encounter = cell.stock(cytosol, "rna_client_26697_encounter", U)
parts = (
    Access(pool=core.pair).named("rna_client_26697_core_access"),
    Access(pool=independent.message).named("rna_client_26697_message_access"),
    CoreRecognition(
        trimer=core.pair, factor=surf.erf3, rna=independent.message, occupied=encounter,
    ).named("rna_client_26697_capture"),
    CoreDelivery(
        occupied=encounter, protected=core.right, selected=independent.bound,
    ).named("rna_client_26697_handoff"),
    Access(pool=encounter).named("rna_client_26697_encounter_access"),
)
start = {
    encounter: 0 * U,
}
