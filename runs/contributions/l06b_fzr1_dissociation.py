"""CDK takes the activator off the APC/C and leaves the core without one.

R-HSA-174139, "Dissociation of phospho-Cdh1 from the APC/C complex", in
Regulation of APC/C activators between G1/S and early anaphase, with the
core subunits ANAPC1, ANAPC2, ANAPC10, ANAPC11, ANAPC15 and ANAPC16 as its
inputs and outputs. l09_fzr1 builds the APC/C-CDH1 ligase and everything it
does, and states the assumption that leaves this reaction out: "At low CDK
activity lump dissociation and rebinding into one irreversible exchange."
Under that assumption CDH1 arrives, displaces CDC20 and never leaves, so
the cell has a ligase that cannot be switched off and no pool of core
without an activator. This writes the off switch.

The question as asked. The pool depleted is the active APC/C-CDH1 ligase
itself, and with it the competent CDH1 that fed it: every phosphorylation
takes one assembled ligase apart. Where the released material acts again,
in two different places. The activator comes off phosphorylated and cannot
rebind in that state, so it waits in a phospho pool until the mark is
removed and it rejoins the competent CDH1 that l09_fzr1's own exchange
draws on. The core comes off bare, and a bare core is the thing a
coactivator can be loaded onto, so it is returned to the active ligase when
competent CDH1 is available. Downstream, every substrate l09_fzr1 ligates
sees the change directly, since they all read the active ligase: late
cyclin B, the displaced CDC20 it disposes of, and the Aurora A that
l09_fbxl7 supplies. Raising CDK activity now spares all three, which is the
behaviour the lumped exchange could not produce.

Evidence
- The event's reference, PMID 10548110, on the mitotic regulation of the
  APC/C activator proteins. The result used here is the one the reaction
  name states: phosphorylation of CDH1 by cyclin-dependent kinase prevents
  its association with the APC/C, so the phosphorylated activator leaves
  and the core is left without one. No rate is taken from it.
- l09_fzr1 owns the ligase, the competent CDH1 pool, the CDC20-bound form
  it comes from, the 1/(U T) coactivator exchange scale and the ceiling on
  the active ligase. None of that is redeclared; this module adds two
  states and three transitions between them and the ones already there.
- l04_rnmt_t77 owns the mitotic CCNB1:CDK1 pair and its ceiling, and
  l10_cdca5_cdk1 and l06b_phf8_cdk1 established how this cell writes a CDK
  mark: one ATP per phosphate, the kinase read and retained, and a lumped
  first-order removal standing for an unidentified phosphatase. The same
  form is used here.
- Packet copy numbers, Niu et al., PMID 35579278, EV2 Tab3: ANAPC1 1.35e4,
  ANAPC2 2.27e4 and ANAPC10 7.13e5 copies per cell in primary human
  hepatocytes. Context only, and informative in one respect: ANAPC10 is
  two orders above the other two, which is what one expects when a subunit
  is not exclusive to this complex, so no core amount is taken from them.
  The bare core starts at zero and is produced only by this reaction.

Measured, borrowed, assumed
- Measured: that CDK phosphorylation of CDH1 dissociates it from the
  APC/C and keeps it off.
- Borrowed: the 1/(U² T) CDK transfer scale and one-ATP-per-mark form from
  l05_cdc25a and l10_cdca5_cdk1; the 1/(U T) coactivator association from
  l09_fzr1's own exchange; the 1/T lumped dephosphorylation scale from
  l10_cdca5_cdk1.
- Assumed: one representative phosphate, where CDH1 carries several CDK
  consensus sites and the cited work does not assign a single decisive
  one; that the phosphorylated activator cannot rebind at all, rather than
  rebinding weakly, which is the strong reading of the result and the same
  all-or-nothing choice l10_cdca5_cdk1 made for its PLK1 requirement; and
  that a bare core takes competent CDH1 at the same rate the CDC20-bound
  core does, since nothing here distinguishes them.
- Compartment: l09_fzr1 places the APC/C and its activator in the cytosol,
  so the cytosolic CCNB1:CDK1 pair of l06_ireb2 is the kinase read here,
  not the nuclear pool l04_rnmt_t77 shuttles it into and that
  l06b_phf8_cdk1 and l06b_ncapd3_cdk1 use for chromatin substrates. The
  real complex is nuclear in mitosis; this follows its owner's placement
  rather than introducing a second APC/C.
- Not attempted: the parallel dissociation of CDC20, the EMI1 inhibitor,
  and APC/C-dependent degradation of CDH1 itself. Each is its own event.

Material
One core and one activator are counted once across every state. The core
passes from the CDC20-bound form through the active ligase to bare and
back; the activator from competent through bound to phospho and back to
competent. Nothing is created or retired here, so neither has a supply or
a loss of its own. Each phosphorylation spends one ATP for one ADP from
the shared pool and each removal returns one phosphate to it, so switching
the ligase off and on again has a real cost, and the kinase is retained.

Change made in another owner's file: l09_fzr1 now shares its competent
CDH1 pool. Its coactivator exchange and the reloading of a bare core both
draw on it, and a pool two components spend needs one policy, declared
with the stock. The active ligase already carries one there. No import of
this module is added, so nothing points back here.

Comparison, once execution returns: with the mitotic pulse of l09_fzr1
supplied, raise the cytosolic CCNB1:CDK1 pair from zero and follow the
active ligase, the bare core, competent and phospho CDH1, late cyclin B,
displaced CDC20 and Aurora A, with the ATP spent on marking and the
phosphate returned. Then hold the kinase and vary the dephosphorylation
rate, which should set how fast the ligase comes back. Count the core and
the activator once through all their states in each case.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ireb2 import pair as cdk1
from runs.contributions.l09_fzr1 import active as ligase, fzr1 as competent
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ActivatorRelease(Component):
    source = (
        "Reactome R-HSA-174139 with its reference PMID 10548110: CDK "
        "phosphorylation of CDH1 prevents its association with the APC/C, "
        "so the activator leaves and the core is left bare. Borrow the "
        "1/(U² T) CDK transfer and one-ATP-per-mark form of l05_cdc25a and "
        "l10_cdca5_cdk1, the 1/(U T) coactivator association of l09_fzr1's "
        "own exchange, and the 1/T lumped removal of l10_cdca5_cdk1 for an "
        "unidentified phosphatase. One representative phosphate stands for "
        "several CDK consensus sites. The phosphorylated activator cannot "
        "rebind at all, the strong reading of the result. The kinase is "
        "read and retained; one core and one activator per ligase."
    )
    kinase: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    dissociate = cycle(
        rate=transfer * kinase * ligase * atp,
        per_cycle=[spend(1, ligase), form(1, core), form(1, marked), move(1, atp, adp)],
        publish_extent=True,
    )
    restore = cycle(
        rate=removal * marked,
        per_cycle=[move(1, marked, competent), form(1, pi)],
        publish_extent=True,
    )
    reload = cycle(
        rate=binding * core * competent,
        per_cycle=[spend(1, core), spend(1, competent), form(1, ligase)],
        publish_extent=True,
    )


# Two new states: the core with no activator on it, and the activator that
# cannot get back on. The ligase, the competent activator and their
# ceilings belong to l09_fzr1.
core = cell.stock(cytosol, "apo_apc_core", U)
marked = cell.stock(cytosol, "phospho_fzr1", U)
parts: tuple[Component, ...] = (
    ActivatorRelease(kinase=cdk1, ligase=ligase, core=core, marked=marked,
                     competent=competent, atp=atp_c, adp=adp_c,
                     pi=phosphate_c).named("l06b_fzr1_cdk_dissociation"),
)
start: dict[Stock, Quantity] = {core: 0 * U, marked: 0 * U}
