"""R-HSA-9860785. PDK1 does not mark PKN2 from solution: it docks,
and while docked it is not marking anything else.

l10_pkn2_akt already carries this event, marking the PKN2 activation
loop at Thr816 by reading active PDPK1 in its rate, and uses the
resulting kinase to complete AKT1 Thr308 without PIP3. Reading the
event's own two references, that reading leaves out the mechanism
they are about.

Balendran et al., J Biol Chem 275:20806 (2000), PMID 10764742, in
cells: PDK1 phosphorylates the activation-loop site of PRK2, which
is PKN2, and the hydrophobic motif of PRK2 binds the PDK1 kinase
domain as a docking site. Mutating the conserved hydrophobic-motif
residues abolishes or reduces both PDK1 binding and activation-loop
phosphorylation, and overexpressing the isolated PRK2 hydrophobic
motif blocks activation-loop phosphorylation and inhibits activation
of PRK2 and of PKCzeta. So the docking is required, and a free
hydrophobic motif competes for the same PDK1. Dettori et al., J Biol
Chem 284:30318 (2009), PMID 19723632, on recombinant PRK2 labelled
in cells: PRK2 is phosphorylated at two sites, the activation loop
and a zipper/turn motif in the C-terminal extension, and
phosphorylation of that second site inhibits the PRK2 interaction
with PDK1; they call this specific to PRK2 among the AGC kinases.

What this file adds. One active PDPK1 of l05_ins_eif4b binds one
unmarked PKN2 of l01_pkn2_cdk10 at the hydrophobic motif,
reversibly. Only the docked pair transfers the Thr816 phosphate, and
on transfer the kinase is released and the product is the active
PKN2 of l10_pkn2_akt that completes AKT1 Thr308. Active PKN2 also
marks the zipper/turn motif of unmarked PKN2, and that marked form
cannot dock, so the route shuts itself down as it runs.

Which enzyme and form participate, and what the change costs
elsewhere: PDPK1 held on PKN2 is PDPK1 that is not marking AKT1
Thr308 on PIP3 (l05_ins_eif4b), SGK2 (l06_pdpk1_sgk2) or SGK3
(l08_pdpk_sgk3), since all three read the same pool and this is the
first route to take the kinase out of it rather than only read it.
So a flow-activated endothelial cell with a large PKN2 cohort
withdraws its PDK1 from the insulin arm while completing AKT1 by the
PIP3-independent one. Compare active AKT1 and SGK3 marking at
matched PDPK1 as the PKN2 cohort is raised, with and without the
zipper/turn feedback. PKN2 is conserved over unmarked, docked,
active and zipper-marked forms plus the CDK10-marked and RhoA-held
forms of l01_pkn2_cdk10. PDPK1 is conserved over free and docked.
One ATP per mark, one phosphate returned per removal.

Replacing the lumped route: set Pkn2Activation.activity in
l10_pkn2_akt to zero to leave only this docked route, as
l12_ist1_spast asks of EnvelopeClosure.severing. Left alone both run
and the default cell is unchanged, since every PKN2 state starts
empty and the cohort is optional there.

Absorbed or unresolved: the 2009 paper does not name the kinase that
marks the zipper/turn motif, and attributing it to active PKN2
itself is an assumption, the one that turns the step into feedback
rather than a sink; an identified kinase would replace it. The
calcium dependence that l10_pkn2_akt applies to its lumped marking is
not repeated here, so this route is calcium-independent and the two
differ in that as well as in the docking; which is right is not
settled by the references read. The hydrophobic-motif competition
Balendran showed by overexpression is represented only as the finite
PDK1 pool, with no free-motif decoy stock, and PKCzeta is not in this
cell. No affinity or rate is taken from either study; encounter and
residence are the cell's unit scales and the transfer borrows the
l10_pkn2_akt coefficient. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pkn2_cdk10 import substrate as resting
from runs.contributions.l05_ins_eif4b import pdpk
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_pkn2_akt import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydrophobicDocking(Component):
    source = (
        "PMID 10764742: the PRK2 hydrophobic motif is a docking site "
        "for the PDK1 kinase domain and is required for activation-loop "
        "phosphorylation. No affinity is reported. Assume one PDK1 per "
        "PKN2 with the cell's standard 1/(U T) encounter and 2 T "
        "residence. Transfer from the docked pair borrows the "
        "1/(U U T) coefficient of the lumped l10_pkn2_akt marking, "
        "taken here on the pair and ATP, and releases the kinase."
    )
    upstream: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=association * upstream * resting,
                 per_cycle=[spend(1, upstream), spend(1, resting), form(1, docked)],
                 publish_extent=True)
    undock = cycle(rate=release * docked,
                   per_cycle=[spend(1, docked), form(1, upstream), form(1, resting)])
    mark = cycle(rate=activity * docked * atp,
                 per_cycle=[spend(1, docked), form(1, upstream), form(1, ready),
                            move(1, atp, adp)],
                 publish_extent=True)


class ZipperTurnFeedback(Component):
    source = (
        "PMID 19723632: a zipper/turn motif phosphorylation inhibits "
        "the PRK2 interaction with PDK1. The kinase is not named "
        "there; active PKN2 is assumed to mark it, which makes the "
        "step a feedback. Borrow the lumped 1/(U U T) marking "
        "coefficient and the 0.25/T lumped phosphatase removal that "
        "l10_pkn2_akt assumes for Thr816. One ATP per mark, one "
        "phosphate returned."
    )
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * resting * atp,
                 per_cycle=[move(1, resting, blocked), move(1, atp, adp)],
                 publish_extent=True)
    clear = cycle(rate=removal * blocked,
                  per_cycle=[move(1, blocked, resting), form(1, phosphate)],
                  publish_extent=True)


docked = cell.stock(cytosol, "pdpk1_pkn2_hydrophobic_motif", U)
blocked = cell.stock(cytosol, "pkn2_zipper_turn_marked", U)
parts: tuple[Component, ...] = (
    HydrophobicDocking(upstream=pdpk, resting=resting, docked=docked, ready=ready,
                       atp=atp_c, adp=adp_c).named("l05_pdpk1_pkn2_docking"),
    ZipperTurnFeedback(kinase=ready, resting=resting, blocked=blocked, atp=atp_c, adp=adp_c,
                       phosphate=phosphate_c).named("l05_pkn2_zipper_turn_feedback"),
    # Docking is the first route to spend active PDPK1 rather than read
    # it, and its loss in l05_ins_eif4b is the other draw, so its one
    # policy is declared here. Undocking and transfer both draw on the
    # pair; the zipper-marked form is drawn by its own removal. Unmarked
    # PKN2 keeps the policy of l01_pkn2_cdk10 and active PKN2 the one
    # implied by its removal in l10_pkn2_akt.
    Access(pool=pdpk).named("l05_active_pdpk1_access"),
    Access(pool=docked).named("l05_pdpk1_pkn2_access"),
    Access(pool=blocked).named("l05_pkn2_zipper_turn_access"),
)
start: dict[Stock, Quantity] = {docked: 0 * U, blocked: 0 * U}
