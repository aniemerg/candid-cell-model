"""Does IQUB keep RSPH3 fit for a radial spoke by keeping ERK off it?

Q86UC2 (RSPH3) with Q8NA54 (IQUB). PMID 36355624 (Zhang et al. 2023,
Hum Reprod 38:168-179) reports that IQUB loss leaves radial spokes
defective by electron microscopy, that IQUB and RSPH3 associate by
co-immunoprecipitation, and that the proposed mechanism is IQUB
recruiting calmodulin at low calcium and so restraining
RSPH3-associated phospho-ERK1/2 activity. The mechanism is the
authors' proposal from mouse knockout and knockin sperm plus western
blots, not a reconstituted reaction, and no rate, affinity or
stoichiometry was reported. Everything quantitative below is borrowed
from the existing cell or assumed, and the whole regulatory arm should
be read as a direction, not a prediction.

Already present, and what is new here. l12_iqub covers the structural
half of the same record: free ciliary IQUB docking RS1 into the
aligned CCDC39/40 repeat. This module adds the distinct regulatory
half, which is absent from the cell: the cytoplasmic IQUB:calmodulin
pool, its calcium condition, its contact with RSPH3, and the ERK arm
that contact restrains. The two halves meet, because the cytoplasmic
IQUB pool declared here is also the source that supplies ciliary free
IQUB, which l12_iqub previously started at zero with no supply at all.

Reconciling the two reported locations. RSPH3 is reported in cytoplasm
and cytoskeleton as well as the axoneme. Only the cytoplasmic,
pre-delivery cohort is modeled, because that is the compartment where
the cell keeps active ERK2 and the traceable calmodulin cohort. The
axonemal cohort is left to the existing delivery and docking route.

The chain, and what another component sees. Competent cytoplasmic
RSPH3 matures into l01_nme5 RS1-without-NME5, which that module
completes with an NME5 complement into the l01_armc2 RS1 cargo, which
ARMC2 and KIF3 ship into the cilium, where l12_iqub docks it and
l12_ccdc39 completes spoke sets, raising l12_spokes beat ATP demand
and closing inner arm vacancies. That precursor had no producer
before, so RSPH3 supply now sets the ceiling on the whole route.
Running the other way, every RSPH3 unit that is holding active ERK2
keeps that ERK2 out of the cytosolic pool that l10_dusp6, l10_dusp7,
l08_pea15 and nuclear entry compete for, and each IQUB:calmodulin
complex holds one calmodulin away from the l01_mylk2 and l01_iqcb1
routes and one IQUB away from ciliary delivery. All are returned on
release.

Two assumptions to name. First, the record does not identify the ERK
substrate behind the spoke defect; phospho-RSPH3 itself is used as the
non-competent species, which is the simplest form that makes the
reported genetic result follow, and it is the first thing to replace
if a substrate is mapped. Second, the calcium condition is modeled by
reading, not consuming, the cytosolic pool, following the note in
l01_iqcb1, as a factor 1 U/(1 U + calcium) that is one at zero calcium
and one half at 1 U. That stands for apo-calmodulin being the form the
IQ motif takes, and contrasts with the l01_mylk2 route, which consumes
four calcium per calmodulin for the Ca4 form. It makes the whole arm
conditional on a resting-calcium cell and does not divide by a pool
that can be empty.

Units and provenance. Measured: the IQUB:RSPH3 association, the
radial spoke defect on IQUB loss, and the rise in phospho-ERK1/2
(PMID 36355624, mouse sperm and human lysates). Borrowed: 1/(U T)
association and a 2 T dwell from l01_armc2 and l12_iqub; the 0.5/(U T)
per-site phosphotransfer scale at unit ATP from l10_dusp7; the 1/T
compartment passage from l01_akap14; two uses per T for a shared free
pool from l09_turnover. Assumed: one calmodulin and one IQUB per
complex, one RSPH3 stalk per RS1, an effective 10 T reset of
phospho-RSPH3 by an unidentified phosphatase, and 10 T maturation of
competent RSPH3 with the remaining RS1 subunits buffered.

Illustrative comparison, not a prediction. With a motile axoneme
supplied as l12_spokes describes, hold RSPH3, ERK2, MEK1 and
calmodulin fixed and give IQUB at 0, 0.5 and 1 U; compare competent
RSPH3, phospho-RSPH3, completed spoke sets and beat ATP demand. Then
repeat at raised cytosolic calcium, which should blunt the IQUB
effect without changing its direction, and with MEK1 raised, which
should deepen it. Implemented and parse-checked only; not exercised
in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_nme5 import first
from runs.contributions.l02_msra import repaired
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp7 import active as erk
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_iqub import iq
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApoCalmodulinContact(Component):
    source = (
        "PMID 36355624 proposes calmodulin recruitment by IQUB at low "
        "calcium, with no affinity measured. Assume one calmodulin per "
        "IQUB and borrow 1/(U T) association with a 2 T dwell from "
        "l01_armc2. Read cytosolic calcium without consuming it, as "
        "l01_iqcb1 does, and scale binding by 1 U/(1 U + calcium) so "
        "the contact is a resting-calcium effect. Calmodulin is "
        "returned whole on release."
    )
    iqub: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * iqub * cam * (1 * U) / (1 * U + ca),
                 per_cycle=[move(1, iqub, held), spend(1, cam)], publish_extent=True)
    leave = cycle(rate=off * held, per_cycle=[move(1, held, iqub), form(1, cam)])


class StalkGuard(Component):
    source = (
        "PMID 36355624 co-immunoprecipitation places IQUB with RSPH3. "
        "Model the complex as occupancy that excludes ERK2 rather than "
        "as an allosteric change, because the record distinguishes "
        "neither. Borrow 1/(U T) association and the 2 T dwell. Both "
        "partners, and the calmodulin the complex carries, are "
        "returned on release."
    )
    guard: Stock = reads_amount(U)
    stalk: Stock = reads_amount(U)
    guarded: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * guard * stalk,
                 per_cycle=[move(1, stalk, guarded), spend(1, guard)], publish_extent=True)
    leave = cycle(rate=off * guarded, per_cycle=[move(1, guarded, stalk), form(1, guard)])


class StalkErkArm(Component):
    source = (
        "PMID 36355624 reports RSPH3-associated phospho-ERK1/2 rising "
        "when IQUB is lost. Use the l10_dusp7 doubly phosphorylated "
        "ERK2 pool as the traceable stand-in for p-ERK1/2; ERK1 is "
        "separate in l06_mapk3. RSPH3 hosts the kinase and the kinase "
        "is retained and released, so it is a catalyst here. The "
        "substrate behind the spoke defect is not identified in the "
        "record; phospho-RSPH3 itself stands in for it, and that is "
        "the assumption to replace first. One ATP per transfer at the "
        "l10_dusp7 per-site scale. The reset absorbs an unidentified "
        "phosphatase as an effective 10 T first-order return, and "
        "releases its phosphate to the shared cytosolic pool."
    )
    stalk: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    recovery = parameter(0.1 / T, nonnegative=True)
    dock = cycle(rate=association * stalk * kinase,
                 per_cycle=[move(1, stalk, engaged), spend(1, kinase)])
    undock = cycle(rate=off * engaged, per_cycle=[move(1, engaged, stalk), form(1, kinase)])
    mark = cycle(rate=transfer * engaged * atp, publish_extent=True,
                 per_cycle=[move(1, engaged, marked), form(1, kinase), move(1, atp, adp)])
    reset = cycle(rate=recovery * marked, publish_extent=True,
                  per_cycle=[move(1, marked, stalk), form(1, pi)])


class StalkMaturation(Component):
    source = (
        "RSPH3 is the radial spoke stalk subunit (RSP3 in the "
        "Chlamydomonas work cited by l01_armc2). Assume one stalk per "
        "RS1 and buffer the remaining subunits, as l01_nme5 buffers "
        "its own. Effective 10 T maturation, replaceable. Only "
        "competent, unphosphorylated and unoccupied stalk matures."
    )
    stalk: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    maturation = parameter(0.1 / T, nonnegative=True)
    mature = flow(source=stalk, target=precursor, rate=maturation * stalk, publish_total=True)


class CiliaryDelivery(Component):
    source = (
        "l12_iqub starts ciliary free IQUB at zero with no supply. "
        "Add the missing one-way delivery from the cytoplasmic pool, "
        "borrowing the 1 T passage of l01_akap14. One way only: "
        "l12_iqub already returns IQUB to its own free ciliary pool on "
        "release, and a return leg here would add a second claim on "
        "that pool, which carries no allocation policy of its own."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    passage = parameter(1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=passage * outside)


iqub = cell.stock(cytosol, "cytosolic_iqub", U)
held = cell.stock(cytosol, "iqub_calmodulin", U)
stalk = cell.stock(cytosol, "spoke_competent_rsph3", U)
guarded = cell.stock(cytosol, "rsph3_iqub_calmodulin", U)
engaged = cell.stock(cytosol, "rsph3_doubly_phosphorylated_erk2", U)
marked = cell.stock(cytosol, "phospho_rsph3", U)
states = (iqub, held, stalk, guarded, engaged, marked)
parts: tuple[Component, ...] = (
    # Three pools here carry several claims apiece, so each gets the one
    # allocation policy of its owner: cytosolic IQUB is claimed by
    # calmodulin binding, ciliary delivery and its own loss; the
    # IQUB:calmodulin complex by its release and by RSPH3 binding; the
    # competent stalk by the guard, the kinase and maturation. Calmodulin,
    # active ERK2, calcium, the RS1 precursor and ciliary free IQUB are
    # left to their owners (l01_mylk2, l12_dusp1, l01_cardiac, l01_nme5
    # and l12_iqub); no policy for any of them is added here.
    Access(pool=iqub).named("l12b_cytosolic_iqub_access"),
    Access(pool=held).named("l12b_iqub_calmodulin_access"),
    Access(pool=stalk).named("l12b_competent_rsph3_access"),
    ApoCalmodulinContact(iqub=iqub, cam=repaired, ca=calcium,
                         held=held).named("l12b_iqub_calmodulin_contact"),
    StalkGuard(guard=held, stalk=stalk, guarded=guarded).named("l12b_rsph3_iqub_guard"),
    StalkErkArm(stalk=stalk, kinase=erk, engaged=engaged, marked=marked, atp=atp_c,
                adp=adp_c, pi=phosphate_c).named("l12b_rsph3_erk_arm"),
    StalkMaturation(stalk=stalk, precursor=first).named("l12b_rsph3_rs1_maturation"),
    CiliaryDelivery(outside=iqub, inside=iq).named("l12b_iqub_ciliary_delivery"),
    synthesis(iqub, 0 * U / T,
              source="No IQUB translation in the cell yet. Optional cytoplasmic pulse for the "
                     "conditional motile axoneme; zero unless a run supplies it."),
    degradation(iqub, 0.05 / T,
                source="No measured IQUB half-life. Borrow the 20 T free lifetime l01_armc2 and "
                       "l01_mylk2 use for free assembly factors. Complexed and delivered IQUB "
                       "is not retired here."),
    synthesis(stalk, 0 * U / T,
              source="No RSPH3 translation in the cell yet. Optional cytoplasmic stalk pulse; "
                     "this is the ceiling on the RS1 route, so a run that wants spokes sets it."),
)
# Count one IQUB across the cytosolic pool, the calmodulin complex and the
# guarded stalk, plus whatever l12_iqub holds in the cilium; one calmodulin
# in the complex and the guarded stalk; one RSPH3 across competent, guarded,
# ERK-engaged and phosphorylated states before it leaves as an RS1 precursor;
# and one ERK2 in each engaged state.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
