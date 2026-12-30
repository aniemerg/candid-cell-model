"""UPF3B core captures a retained junction before transfer to the existing UPF2-dependent
kinase step.

Human Complex Portal CPX-26698 describes an inferred UPF1-UPF2-UPF3B surveillance core.
Human molecular evidence supports interaction of that trimer with an exon junction
complex (EJC, PMID 18066079), a role of CASC3 in junction-associated surveillance (PMID
32621609) and participation of release factors and SMG1C before UPF1 phosphorylation
(PMID 16452507). Recruitment of a preassembled trimer in this order is an assumption. It
is not required for all messages.

Assume the trimer first encounters the retained junction. Either chemical form of eRF1
then competes for that same reversible encounter with eRF3.

Reuse the retained CASC3, EJC and RNA as a single input. Every new state holds one of
each, alongside UPF1, UPF2 and UPF3B. The release-factor states also contain one eRF3
and one eRF1 of the indicated form. Dissociation restores the exact inputs. Assume CASC3
and both release factors leave on kinase capture.

The assembled EJC-UPF3B-SMG1C-UPF1-RNA unit retains UPF2. Existing MobileAdaptor
licenses it with one representative ATP transfer, returning EJC, UPF3B and kinase. Its
later exposure releases UPF2. No additional phosphorylation is made here.

Each new intermediate starts empty. Existing protein, RNA and cofactor inputs retain
their original owners. Amounts U and times T are illustrative. Assume mass action with
the chosen encounter and handoff hazards at unit partners, and first-order escape. Rates
and encounter order are unmeasured. Access apportions simultaneous withdrawals subject
to its existing 2/T ceiling.
"""
from cellmodel import Component, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import bl_cpx_26698 as core, l04_casc3 as junction
from runs.contributions import l04_smg1 as nmd, l04_surf as surf, l04_upf2 as adaptor
from runs.contributions import l10_jmjd4 as erf
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionRecognition(Component):
    source = 'PMIDs 18066079 and 32621609. Assume a reversible encounter with the CASC3-retained EJC.'
    trimer: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=(association * trimer * cargo),
        per_cycle=[
            spend(1, trimer), spend(1, cargo), form(1, occupied),
        ],
        publish_extent=True,
    )
    release = parameter(1 / T, nonnegative=True)
    escape = cycle(
        rate=release * occupied,
        per_cycle=[
            spend(1, occupied), form(1, trimer), form(1, cargo),
        ],
    )


class ReleaseFactorCapture(Component):
    source = 'PMID 16452507. Retain one eRF1 and one eRF3 through the encounter. Order is assumed.'
    recognized: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=(association * recognized * first * third),
        per_cycle=[
            spend(1, recognized), spend(1, first), spend(1, third), form(1, occupied),
        ],
        publish_extent=True,
    )
    release = parameter(1 / T, nonnegative=True)
    escape = cycle(
        rate=release * occupied,
        per_cycle=[
            spend(1, occupied), form(1, recognized), form(1, first), form(1, third),
        ],
    )


class JunctionDelivery(Component):
    source = 'Assume CASC3 and both release factors return upon SMG1C capture, leaving UPF2 on the RNA.'
    occupied: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=(association * occupied * kinase),
        per_cycle=[
            spend(1, occupied), spend(1, kinase), form(1, first), form(1, third), form(1,
            accessory), form(1, docked),
        ],
        publish_extent=True,
    )


recognized = cell.stock(cytosol, "rna_client_26698_recognized", U)
plain_encounter = cell.stock(cytosol, "rna_client_26698_plain_encounter", U)
hydroxylated_encounter = cell.stock(cytosol, "rna_client_26698_hydroxylated_encounter", U)
parts = (
    Access(pool=core.assembled).named("rna_client_26698_core_access"),
    JunctionRecognition(
        trimer=core.assembled, cargo=junction.retained, occupied=recognized,
    ).named("rna_client_26698_capture"),
    ReleaseFactorCapture(
        recognized=recognized, first=erf.free, third=surf.erf3, occupied=plain_encounter,
    ).named("rna_client_26698_plain_capture"),
    JunctionDelivery(
        occupied=plain_encounter, kinase=nmd.active, first=erf.free, third=surf.erf3,
        accessory=junction.factor, docked=adaptor.held,
    ).named("rna_client_26698_plain_handoff"),
    ReleaseFactorCapture(
        recognized=recognized, first=erf.modified, third=surf.erf3,
        occupied=hydroxylated_encounter,
    ).named("rna_client_26698_hydroxylated_capture"),
    JunctionDelivery(
        occupied=hydroxylated_encounter, kinase=nmd.active, first=erf.modified,
        third=surf.erf3, accessory=junction.factor, docked=adaptor.held,
    ).named("rna_client_26698_hydroxylated_handoff"),
    Access(pool=recognized).named("rna_client_26698_recognized_access"),
    Access(pool=plain_encounter).named("rna_client_26698_plain_encounter_access"),
    Access(pool=hydroxylated_encounter).named("rna_client_26698_hydroxylated_encounter_access"),
)
start = {
    recognized: 0 * U,
    plain_encounter: 0 * U,
    hydroxylated_encounter: 0 * U,
}
