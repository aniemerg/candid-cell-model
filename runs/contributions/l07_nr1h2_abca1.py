"""LXR beta sits on surface ABCA1 and holds it inert until sterol arrives.

R-HSA-9619756: NR1H2 binds ABCA1. Its references are PMIDs 18782758
and 21507939.

Measured, and unusually complete for this cell. Hozoji 2008 (PMID
18782758, J Biol Chem) showed the LXRbeta/RXR complex binding directly
to ABCA1 on the plasma membrane of macrophages: when cholesterol does
not accumulate the ABCA1-LXRbeta/RXR complex sits at the membrane but
is inert, and when cholesterol accumulates oxysterols bind LXRbeta,
the complex dissociates from ABCA1, and ABCA1 activity is restored.
Hozoji-Inada 2011 (PMID 21507939, same journal) mapped the contact to
the C-terminal 2247-LTSFL-2251 of ABCA1 and found that without
cholesterol accumulation the complex localizes stably to the plasma
membrane while apolipoprotein A-I binding and cholesterol efflux do
not occur, and that LXR ligands cause LXRbeta to dissociate, freeing
ABCA1 for apoA-I binding and efflux. So this is a post-translational
brake on a transporter, with a measured trigger, not another
transcriptional step.

Which makes it the counterpart of a route this cell already has.
l07_abca1_lxr_ligand uses the ER 25-hydroxycholesterol of l06_ch25h to
take NCOR1 off the corepressor-held ABCA1 gene, so the same sterol
that turns the gene on also, here, takes the brake off the protein the
gene makes. One sterol input now reaches ABCA1 at both levels, which
is what the 2008 paper describes, and neither route was built to
assume the other.

New stock, and what it pools. NR1H2 has no pool anywhere in this cell:
l04_fasn_lxr, l04_srebf1_lxr and l04_abca1_ppara all record that the
single LXR alpha stands in for the family at the gene, and that NR1H2
and RXRB have no pools of their own. A membrane-facing LXRbeta pool is
therefore declared here, with one optional supply at zero and one loss,
and it is kept separate from that nuclear LXR alpha on purpose: this
is the plasma-membrane fraction bound to a transporter, not the
promoter-bound receptor, and merging them would make one molecule do
both jobs. RXRB stays implicit inside the complex, as the papers'
LXRbeta/RXR complex and the rest of this cell treat it. Cytosol
indexes the membrane-facing boundary, as it does in l09_abca1 and
l08_fatp4.

How the sterol is read, and why not held. The release rises with
25-hydroxycholesterol read as a concentration with a 1 U midpoint and
up to a fivefold gain, the form l07_pparg_corepressor uses for its own
agonist-driven corepressor release. It is read, not consumed, which
matters because l07_abca1_lxr_ligand counts one 25HC in each liganded
gene state: reading it here keeps the two routes from both claiming
the same molecules. A basal release of 0.1/T stands beside the gated
term, because the papers report a stable complex rather than a
permanent one, and because Hozoji 2008 measured ABCA1 protein turning
over with a half-life of 1-2 h, which no permanent complex could
survive. That hour figure is not mapped to T and sets no rate here;
ABCA1's own loss stays with its owner, and the held form is given no
loss of its own, so being held protects it, which is an upper bound on
the protection and the first thing to revisit.

What becomes limiting and what sees it. The free LXRbeta pool is the
input and is absent by default. Each complex formed takes one surface
active ABCA1 out of the pool of l09_abca1, under its one sharing
policy there, so outward phosphatidylcholine movement falls, the PKA
phosphorylation route of l08b_abca1_pka has less substrate, and the
OSBP commitment of l11b_osbp_abca1 and the apoA-I lipidation beyond it
lose the transporter too. Each complex also reads, but does not take,
the same sterol pool that INSIG retention of SCAP, OSBP transfer and
the ABCA1 gene all respond to, so a cholesterol-loading pulse releases
the brake at the same time as it opens the gene.

Conditional on a macrophage-like loading context: LXRbeta supply is
zero by default and the CH25H route supplies the sterol only on a
pulse, so nothing is held in the generic baseline and the ABCA1
routes behave exactly as before. Compare an LXRbeta pulse with none at
low and high 25-hydroxycholesterol, and follow the held complex,
surface active ABCA1, outward PC movement and the phosphorylated and
OSBP-committed fractions. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l06_ch25h import ligand as sterol
from runs.contributions.l09_abca1 import active as abca1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransporterBrake(Component):
    source = (
        "PMIDs 18782758 and 21507939: the LXRbeta/RXR complex binds "
        "ABCA1 at the plasma membrane and holds it inert, and oxysterol "
        "binding to LXRbeta dissociates it, restoring activity. One "
        "receptor per transporter, with RXRB implicit. Assume the 1/(U T) "
        "contact and 0.1/T basal release this cell uses for membrane "
        "complexes, with the sterol read at a 1 U midpoint for a gain of "
        "up to fivefold, the form of the agonist-driven corepressor "
        "release in l07_pparg_corepressor. The sterol is read, not "
        "consumed, so it is not double-counted against the liganded gene "
        "states of l07_abca1_lxr_ligand. No affinity or rate was reported."
    )
    receptor: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    gain = parameter(4, nonnegative=True)
    midpoint = parameter(1 * U)
    engage = cycle(
        rate=association * receptor * transporter,
        per_cycle=[spend(1, receptor), spend(1, transporter), form(1, held)],
        publish_extent=True,
    )
    release = cycle(
        rate=basal * held * (1 + gain * sterol / (midpoint + sterol)),
        per_cycle=[spend(1, held), form(1, receptor), form(1, transporter)],
        publish_extent=True,
    )


receptor = cell.stock(cytosol, "available_nr1h2", U)
held = cell.stock(cytosol, "nr1h2_abca1", U)
# Surface active ABCA1 keeps its one sharing policy in l09_abca1 and its
# turnover with its owner, and the 25-hydroxycholesterol pool its
# declaration in l06_ch25h, read here and not taken. Free LXRbeta is
# drawn by the contact and by its loss, so its one policy sits here with
# its owner. The held complex is drawn only by its own release.
parts: tuple[Component, ...] = (
    pt.synthesis(receptor, 0 * U / T,
                 source="Conditional membrane-facing LXRbeta, absent by default. Kept separate "
                        "from the nuclear LXR alpha that the ABCA1 gene reads."),
    pt.degradation(receptor, 0.1 / T,
                   source="Borrow the 10 T free receptor lifetime this cell uses for FOXA2 and "
                          "KLF4. Bound LXRbeta is protected, which is an assumption."),
    Access(pool=receptor).named("l07_available_nr1h2_access"),
    TransporterBrake(receptor=receptor, transporter=abca1, held=held,
                     sterol=sterol).named("l07_nr1h2_abca1_brake"),
)
# No receptor and no held transporter at the start.
start: dict[Stock, Quantity] = {receptor: 0 * U, held: 0 * U}
