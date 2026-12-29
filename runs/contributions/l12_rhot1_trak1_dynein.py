"""UPB-Q8IXI2-Q9UPV9, the retrograde half of Miro1-TRAK1 transport.

The RHOT1-TRAK1 association itself is already in the cell: PMID 16630562
(Fransson et al. 2006, Biochem Biophys Res Commun 344:500-510, cultured
COS cells) showed Miro-1 and Miro-2 bind OIP106 (TRAK1) and GRIF-1
(TRAK2), and l01b_kif5c_trak1 builds the kinesin-1 arm from exactly
those inputs. That module and l12_trak2_rhot1 both record the dynein
half of TRAK1 transport as left out, not zero. This module adds it, the
distinct supported step rather than a second copy of the same binding.

Evidence for the added step: PMID 23395375 (van Spronsen et al. 2013,
Neuron 77:485-502, neurons) reports that TRAK1 binds both kinesin-1 and
dynein/dynactin, while TRAK2 predominantly interacts with dynein and its
head-to-tail conformation interferes with kinesin-1 binding. Measured
there: the two binding profiles, the axonal versus dendritic bias, and
the axon-outgrowth requirement. No affinity, velocity or run length is
taken from it; the abstract reports none.

What changes and what another component sees. One untagged outer
membrane RHOT1 (state 0 of l01_rhot1), one TRAK1 (the single TRAK1
stock, named for its endosomal use in l12_trak1), one free cytoplasmic
dynein-1 and one free dynactin form a loaded retrograde unit, which
makes runs on the shared microtubule polymer of l06_ift74 for one pooled
ATP equivalent each and then returns all four members. So the dynein and
dynactin held on mitochondria are unavailable to BICD2 retrograde
delivery in l11_dynactin, to cortical NuMA loading in l12_numa1, to
kinetochore corona loading in l01_knl and to the other users of those
two pools; the TRAK1 held is unavailable for Hrs-dependent EGFR sorting
in l12_trak1 and for the kinesin-1 arm in l01b_kif5c_trak1; and the
RHOT1 held leaves the Parkin ubiquitin ladder of l01_rhot1 and both
kinesin routes until a run ends. The run count is the transport readout,
because the cell carries no positional mitochondrial stock.

Approximations. Capture is one four-way step, not Miro1 binding TRAK1
and then TRAK1 recruiting the dynein-dynactin pair, for the same reason
l01b_kif5c_trak1 keeps its kinesin capture in one step: a separate
Miro1:TRAK1 stock here would be a second, parallel representation of a
contact that module already holds inside its loaded unit. The lumped
constant therefore absorbs the stepwise order, the dynactin and Lis1
activation steps, and TRAK1 dimerisation. Calcium arrest through the
RHOT1 EF hands, modelled for the TRAK2 kinesin arm in l12_trak2_rhot1
from PMIDs 19135897 and 19249275, is left out here because those
experiments scored kinesin-driven movement; its effect on the dynein arm
is unknown, not zero. Direction is implicit: this unit is counted as the
minus-end arm and the kinesin arms as plus-end, with no position tracked.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_rhot1 import states
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynactin, dynein
from runs.contributions.l12_trak1 import trak
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RetrogradeMitochondrialLoading(Component):
    """Dynein-dynactin loading on Miro1-held TRAK1 and one minus-end run.

    Borrowed: 0.5/(U^2 T) is the three-way capture scale used both by
    l11_dynactin for dynein-dynactin-BICD2 and by l01b_kif5c_trak1 for
    the kinesin arm, extended to 0.5/(U^3 T) for the fourth partner at
    the same per-partner scale; 1/T unproductive release from the
    l11_dynactin dissociate step; 1/(U T) run at unit ATP with a 1 U
    half-scale for track from l01b_kif5c_trak1, with one lumped ATP
    hydrolysis per completed run. Assumed: one of each member per unit,
    loaded RHOT1 protected from Parkin tagging until the run ends, and
    all four members returning together. None of these is measured.
    """
    miro: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    load = cycle(rate=capture * miro * adaptor * motor * scaffold,
                 per_cycle=[move(1, miro, loaded), spend(1, adaptor), spend(1, motor),
                            spend(1, scaffold)])
    unload = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, miro), form(1, adaptor), form(1, motor),
                              form(1, scaffold)])
    run = cycle(rate=travel * loaded * atp * track / (track + half),
                per_cycle=[move(1, loaded, miro), move(1, atp, adp), form(1, pi),
                           form(1, adaptor), form(1, motor), form(1, scaffold)],
                publish_extent=True)


loaded = cell.stock(cytosol, "rhot1_trak1_dynein_dynactin", U)
parts: tuple[Component, ...] = (
    RetrogradeMitochondrialLoading(miro=states[0], adaptor=trak, motor=dynein, scaffold=dynactin,
                                   track=polymer, loaded=loaded, atp=atp_c, adp=adp_c,
                                   pi=phosphate_c).named("l12_rhot1_trak1_dynein_run"),
    Access(pool=loaded).named("l12_rhot1_trak1_dynein_access"),
)
# Existing policies cover the borrowed pools: rhot1_access_0 in l01_rhot1,
# endosomal_trak1_access in l09_plekhf2, the dynein share in l11_dynactin
# and the dynactin share in l01_knl. None is duplicated here.
# A loaded unit counts once toward RHOT1, TRAK1, dynein and dynactin.
# Compare minus-end run count, free dynein and BICD2 cargo delivery across
# TRAK1 at fixed RHOT1, and against the kinesin arm at matched inputs.
start: dict[Stock, Quantity] = {loaded: 0 * U}
