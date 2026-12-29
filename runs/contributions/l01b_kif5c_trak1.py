"""UPB-O60282-Q9UPV9. TRAK1 loads kinesin-1 onto mitochondria.

PMID 15644324 (Brickley et al. 2005, J Biol Chem; transfected HEK293
cells, brain and heart tissue, two-hybrid): OIP106 (TRAK1) and GRIF-1
coimmunoprecipitate with endogenous kinesin heavy chain and with
KIF5C, and both associate with mitochondria. Direct binding to KIF5C
was mapped for GRIF-1. PMID 16630562 (Fransson et al. 2006, Biochem
Biophys Res Commun; cultured cells): Miro-1 on the mitochondrial
outer membrane binds OIP106 and GRIF-1, linking mitochondria to the
microtubule transport machinery. No affinity, run length or rate is
taken from either paper.

One free TRAK1, one mobile kinesin-1 and one untagged outer-membrane
RHOT1 (l01_rhot1 state 0) form a loaded unit. A loaded unit makes one
outward run on shared track with one pooled ATP and then returns all
three members. The published run count is the mitochondrial movement
readout, because the cell has no positional mitochondrial stock.

What other mechanisms see: Parkin tagging and proteasomal removal of
RHOT1 (l01_rhot1) lower the RHOT1 available for loading, so runs fall
as tagging proceeds and USP30 rescue restores them. Kinesin-1 held on
mitochondria is unavailable for GluA2, caytaxin and the other cargo
routes on l01_syne4 mobile. TRAK1 held is unavailable for Hrs-dependent
EGFR sorting (l12_trak1), and each run spends cytosolic ATP.

Assumed: the mobile kinesin-1 pool stands for KIF5C-containing
motors as in l12_kif5c, TRAK1 uses the one TRAK1 stock in the cell
(named for its endosomal use), one of each member per unit, loaded
RHOT1 is protected from tagging until the run ends, and calcium
arrest through the RHOT1 EF hands and the dynein half of TRAK1
transport are left out. Count a loaded unit once toward RHOT1, TRAK1
and kinesin-1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_rhot1 import states
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_trak1 import trak
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitochondrialLoading(Component):
    source = (
        "PMIDs 15644324 and 16630562. Rates assumed, borrowed from "
        "l12_kif5c: 0.5/(U U T) three-way capture, 1/(U T) run at unit "
        "ATP with half-scale 1 U track, and one lumped ATP hydrolysis "
        "per completed run. Members return together at the end of a run."
    )
    miro: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    load = cycle(rate=capture * motor * adaptor * miro,
                 per_cycle=[move(1, miro, loaded), spend(1, motor), spend(1, adaptor)])
    run = cycle(rate=travel * loaded * atp * track / (track + half),
                per_cycle=[move(1, loaded, miro), move(1, atp, adp), form(1, pi),
                           form(1, motor), form(1, adaptor)], publish_extent=True)


loaded = cell.stock(cytosol, "rhot1_trak1_kinesin1", U)
parts: tuple[Component, ...] = (
    MitochondrialLoading(miro=states[0], adaptor=trak, motor=mobile, track=polymer, loaded=loaded,
                         atp=atp_c, adp=adp_c, pi=phosphate_c).named("l01b_kif5c_trak1_mitochondria"),
)
# Compare run count, free kinesin-1 and Hrs-sorted EGFR across TRAK1
# at fixed RHOT1, then across phospho-Parkin at fixed TRAK1.
# Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {loaded: 0 * U}
