"""GSK-3beta marks CRMP5 at Thr516, and only the marked form takes MAP2C
and a tubulin dimer out of circulation.

The step behind the signed edge. The edge establishes nothing, so the
record was read. Measured, Brot 2014 Eur J Neurosci 40:3010 (PMID
25040932, PC12 cells and cultured mouse hippocampal neurons): CRMP5
restricts the growth-promoting effect of CRMP2 and inhibits dendrite
outgrowth, and it does so when bound to tubulin and to the
microtubule-associated protein MAP2; of its four known phosphorylation
sites only Thr516 is required for that inhibition, a non-phosphorylatable
mutant loses the inhibitory function while a phosphomimetic keeps it,
Thr516 phosphorylation is essential for CRMP5's tubulin binding, and
GSK-3beta phosphorylates Thr516. So the physiological step behind the
negative sign is a phospho-dependent sequestration: marked CRMP5 holds
MAP2 and tubulin, and that is what makes it inhibitory.

What is new. runs.contributions.l01_map2c carries MAP2C through MARK1
phosphorylation and lattice protection, runs.contributions.l01_crmp2 and
l12_dpysl2 carry CRMP2, and runs.contributions.l09_fbxo17 carries the
GSK-3beta pool that l09_gsk3_gli3 and l01_sema3a already draw on.
DPYSL5 was not in the cell, so neither the mark nor the sequestration
could be seen, and MAP2C had no competitor outside the microtubule
itself.

What changes over time: resting CRMP5 is supplied and lost, GSK-3beta
marks it at Thr516 at the cost of one ATP, an effective phosphatase
removes the mark and returns one phosphate, and only the marked form
assembles a reversible complex holding one MAP2C and one soluble
tubulin dimer.

What another component sees, by stock:

* runs.contributions.l01_map2c owns the available MAP2C pool and its
  allocation. Two of its own components already draw on it to protect
  lattice dimers and nascent axonal tracks; sequestration here is a
  third claim, so marked CRMP5 lowers both protected polymer and the
  reserved nascent track, which is where that module's comparison with
  kinesin delivery and tau capture sits. MAP2C is returned whole on
  release.
* runs.contributions.l06_ift74 owns the soluble tubulin dimers and
  their allocation. One dimer per complex is held away from every
  nucleator in the cell, among them the gamma-TuRC routes of l01_nme7,
  l12_lrrk1 and l02b_turc_cm1_activation and the basal growth flow
  there. Also returned whole on release.
* runs.contributions.l09_fbxo17 owns GSK-3beta. It is read and
  retained, never spent, so the mark costs the kinase nothing and the
  GLI3 and CRMP2 routes that read the same pool are unaffected in
  amount. ATP and ADP stay with runs.contributions.l10_exchange and the
  released phosphate goes to runs.contributions.l10_nak's pool.

The downstream partner change the assignment asks for is MAP2's own
job: a MAP2C held by marked CRMP5 is one not covering a microtubule
dimer, so the lattice it would have protected stays available to the
dendritic kinesin route and to tau, which is the direction the record's
outgrowth inhibition implies without this module predicting outgrowth.

What is left out. CRMP2 is in the cell but the record's framing, that
CRMP5 restricts CRMP2's growth-promoting effect, is not built as a
direct CRMP5-CRMP2 interaction: the record attributes the inhibition to
tubulin and MAP2 binding, so the restriction appears here only through
the shared tubulin pool that l01_crmp2 and l12_dpysl2 also draw on.
The three sites the record found dispensable, Thr509, Thr514 and
Ser534, are not modelled, and neither is the phosphatase that removes
Thr516; the reset below is an effective first-order return standing in
for it.

Conditional on the relevant state: the mark needs GSK-3beta and the
complex needs the mark, so with no kinase there is no sequestration at
all, which is the record's central result. Resting CRMP5 is zero by
default, so the reference cell is unchanged. Early neuronal context in
the record; nothing here is conditional on a neuronal marker, which is
a limitation.

Suggested comparison, once runs are enabled again: supply resting
CRMP5 and read the marked form, the sequestering complex, available
MAP2C, protected lattice dimers and soluble tubulin, with GSK-3beta
present and withheld. Nothing here predicts dendrite length.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_map2c import free as map2c
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l09_fbxo17 import client as gsk3b
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Thr516Mark(Component):
    """GSK-3beta writes the one site that licenses sequestration."""

    source = (
        "Measured, PMID 25040932: GSK-3beta phosphorylates CRMP5 at "
        "Thr516 and only that site is required for the inhibition of "
        "neurite outgrowth, with a non-phosphorylatable mutant losing "
        "and a phosphomimetic keeping the function. Direction and site "
        "identity only; no rate, Km or stoichiometry is reported, so "
        "none is taken. Borrowed: the 1/(U U T) per-site transfer at "
        "unit kinase and ATP that l01_sema3a uses for its own "
        "GSK-3beta step on CRMP2, so the two CRMP family substrates "
        "are marked on the same assumed terms. Assumed: one tracked "
        "phosphate per CRMP5, the three dispensable sites left out, "
        "and an effective 10 T first-order reset standing for an "
        "unidentified phosphatase, the same stand-in and value "
        "l12b_rsph3_iqub uses for its own unknown phosphatase. The "
        "kinase is retained through every transfer and water and "
        "protons are buffered. One ATP in, one ADP back, and the "
        "phosphate released to the shared pool only on reset."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.1 / T, nonnegative=True)
    mark = cycle(
        rate=transfer * kinase * plain * atp,
        per_cycle=[move(1, plain, marked), move(1, atp, adp)],
        publish_extent=True,
    )
    reset = cycle(
        rate=recovery * marked,
        per_cycle=[move(1, marked, plain), form(1, pi)],
        publish_extent=True,
    )


class MapTubulinSequestration(Component):
    """Marked CRMP5 holds one MAP2C and one tubulin dimer."""

    source = (
        "Measured, PMID 25040932 and the background it rests on: CRMP5 "
        "inhibits dendrite outgrowth when bound to tubulin and MAP2, "
        "and Thr516 phosphorylation is essential for the tubulin "
        "binding. Direction only; no affinity, stoichiometry or "
        "residence time is reported, so none is taken. Assumed: one "
        "MAP2C and one soluble tubulin dimer per marked CRMP5, taken "
        "together in one step because the record treats the two "
        "contacts as one inhibitory state rather than resolving an "
        "order; what that absorbs is whichever binds first and whether "
        "either can be held alone. Assumed: only the marked form binds, "
        "which is what the phosphomimetic and non-phosphorylatable "
        "results support for tubulin and is extended here to MAP2 as "
        "the simplest reading. Borrowed: 1/(U U T) three-way capture "
        "and 0.5/T release, the ternary capture scale and dwell "
        "l01_sema3a and the house contact classes use, so this complex "
        "bids for MAP2C against lattice protection on equal assumed "
        "terms. MAP2C and the tubulin dimer are returned whole, and "
        "the CRMP5 keeps its phosphate while held."
    )
    marked: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=capture * marked * partner * dimer,
        per_cycle=[move(1, marked, complexed), spend(1, partner), spend(1, dimer)],
        publish_extent=True,
    )
    leave = cycle(
        rate=off * complexed,
        per_cycle=[move(1, complexed, marked), form(1, partner), form(1, dimer)],
    )


# Owned here: the three CRMP5 states. MAP2C stays with l01_map2c and its
# allocation, soluble tubulin with l06_ift74 and its allocation,
# GSK-3beta with l09_fbxo17, ATP with l10_exchange and phosphate with
# l10_nak. Supply and loss are declared for the resting form only, since
# that is where an unmarked chain enters and leaves; the marked and
# complexed states are treated as protected, as the other modules in
# this cell treat their engaged states. All three start at zero as a
# stated condition, not as an unknown.
plain = cell.stock(cytosol, "resting_dpysl5", U)
marked = cell.stock(cytosol, "dpysl5_pthr516", U)
complexed = cell.stock(cytosol, "dpysl5_pthr516_map2c_tubulin", U)
parts: tuple[Component, ...] = (
    # Two claims fall on the resting form, marking and its own loss, and
    # two on the marked form, sequestration and the phosphatase reset,
    # so both get the one ceiling of their owner. The complex is spent
    # by one cycle only.
    Access(pool=plain).named("l02b_resting_dpysl5_access"),
    Access(pool=marked).named("l02b_dpysl5_pthr516_access"),
    Thr516Mark(kinase=gsk3b, plain=plain, marked=marked, atp=atp_c, adp=adp_c,
               pi=phosphate_c).named("l02b_dpysl5_thr516_mark"),
    MapTubulinSequestration(marked=marked, partner=map2c, dimer=soluble,
                            complexed=complexed).named("l02b_dpysl5_map2c_sequestration"),
    synthesis(plain, 0 * U / T,
              source="No DPYSL5 translation in the cell yet. Optional early neuronal cohort; this "
                     "is the ceiling on the whole route, so a run that wants it sets it."),
    degradation(plain, 0.05 / T,
                source="No measured DPYSL5 half-life. Borrow the 20 T free lifetime l01_map2c's "
                       "neighbours and l12b_rsph3_iqub use for free cytoskeletal factors. Marked "
                       "and complexed CRMP5 is not retired here."),
)
# One CRMP5 is counted across the resting, marked and complexed states;
# one MAP2C and one tubulin dimer in the complex, on top of whatever
# l01_map2c and l06_ift74 hold elsewhere.
start: dict[Stock, Quantity] = {plain: 0 * U, marked: 0 * U, complexed: 0 * U}
