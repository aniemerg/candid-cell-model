"""R-HSA-9624353. LXR at the two PLTP response elements.

Measured. Laffitte 2002 (PMID 12454263, murine and human
macrophages, Affymetrix arrays and Northern blots) finds PLTP
induced sixfold by ligands for LXR together with RXR, and identifies
and characterises two functional LXR response elements in the
proximal promoter of the human PLTP gene: one a traditional direct
repeat separated by 4 bp, the other novel, an inverted repeat
separated by 1 bp that is identical to the farnesoid X receptor
response element, so the gene is a direct target of both receptors.
Mak 2003 (PMID 12612088, HepG2 cells, mouse liver, macrophages)
finds LXR ligands induce PLTP in liver and macrophages, that plasma
phospholipid transfer activity rises on the synthetic ligand GW3965,
that induction is lost in animals lacking both LXRalpha and LXRbeta,
and that the promoter carries a high-affinity LXRE bound in vitro by
LXR/RXR heterodimers.

Not measured here: any rate or occupancy, the relative strength of
the two elements, and any constant for the heterodimer at either.

What is new. l11_pltp runs secreted PLTP loading extracellular
vesicle PE and delivering it to the HDL pool, which l08_ildr1 senses
and which l08_pltp_abca1, l10_cetp, l08_lcat and l11_scarb1 also
work on, but the transfer protein arrived only as a fixed effective
supply with nothing behind it. The cell also holds available LXR
alpha (l04_mir613 owns it, with its translation, loss and policy),
which so far occupied the ABCA1, ABCG1, ABCG4 and UGT1A3 elements.
Join them. Available LXR alpha occupies a PLTP element, with RXR
implicit and permissive as in l04_abca1_ppara and l07_lxr_ugt1a3,
and the occupied element templates PLTP message off the shared Pol II
completion share. That message then scales the one existing supply of
secreted PLTP, up to the measured sixfold. No second source is added
and the supply keeps its one owner.

What becomes limiting, and who sees it. Available LXR alpha: with
two elements per gene this cohort takes twice as much receptor per
locus as the single-element genes, so every occupied PLTP element
withholds one from the ABCA1 corepressor hold, the ABCG1 and ABCG4
elements and the UGT1A3 element, which draw the same pool, and from
the free-receptor loss of l04_mir613. Downstream, more secreted PLTP
loads more vesicle PE and engages more HDL, so less HDL is left
offered for ILDR1 signalling while transfer is in progress, and the
donor PE pool falls faster. The message also competes for ribosomes
only indirectly, since the supply absorbs translation.

Borrowed. The l04_nkx28 open-dependent 1/(U T) capture and 2 T
residence, as l07_lxr_ugt1a3 uses for LXR alpha at its element; Mak
2003 calls the site high-affinity but reports no constant, so the
shared scale stands. The l04_mnt completion share per occupied
element and its message decay. The 0.001 U synthetic locus weight of
l04_nkx28 and l07_lxr_ugt1a3, here twice over for the two measured
elements. The 0.001 U message midpoint used for the other induced
supplies in this cell.

Measured rather than borrowed, for once, in the response itself: the
induction factor is 6, Laffitte's figure, written as the supply's own
baseline times one plus five times the saturating message fraction,
so saturating message gives exactly sixfold. That form needs a
nonzero basal supply to act on, which is also what a sixfold
induction over basal means experimentally; l11_pltp defaults its
supply to zero, so a comparison has to supply a basal PLTP input
first. That is stated here rather than worked around by giving the
gene a second source.

Assumed. One LXR alpha per element and two element equivalents per
locus, which is a lumping choice for the measured pair and takes them
as equal, something the paper does not settle. The supply absorbs
PLTP translation, secretion and any maturation, which is what
l11_pltp already means by secreted PLTP. LXR beta, which Mak 2003
shows is also required, and RXR beta, whose hepatocyte abundance the
packet quotes at 2.54e4 copies per cell (PMID 35579278, EV2 Tab3 row
3974), are not given nuclear partner amounts here and are unknown,
not zero. FXR competition at the second, inverted-repeat element is
not represented, although the paper shows that element is identical
to the FXRE, so an FXR pool would take sites from LXR rather than
simply add to them. The macrophage and lesion context of these papers
is not imposed on the cell.

Conditional on a cell with the receptor and a basal supply:
available LXR alpha starts at zero in l04_mir613 and the PLTP supply
at zero in l11_pltp, so nothing changes by default. Compare secreted
PLTP, loaded PLTP, engaged and offered HDL, the delivered PE tracer
and the ABCA1 and ABCG1 elements at a fixed basal PLTP supply with
and without an LXR alpha pulse. Count one receptor and one element
per occupied state. PLTP keeps one supply and one loss, and is
retained at every transfer. Implemented and parsed only, not run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l11_pltp as transfer, transcription as tx, translation as tr
from runs.contributions.l04_mir613 import receptor
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class PltpElement(PromoterBinding):
    source = (
        "R-HSA-9624353, PMID 12454263 for the two functional LXREs in the "
        "human PLTP proximal promoter and PMID 12612088 for a high-affinity "
        "element bound by LXR/RXR heterodimers. One LXR alpha per element, "
        "RXR implicit and permissive. Borrow the l04_nkx28 open-dependent "
        "1/(U T) capture and 2 T residence, as l07_lxr_ugt1a3 does; no "
        "constant is reported."
    )


class PltpOutput(MNTTemplate):
    source = (
        "PMID 12612088, direction only. Borrow the l04_mnt completion share "
        "per occupied element, the same weight for each of the two elements."
    )


class PltpInduction(Component):
    source = (
        "PMID 12454263: PLTP is induced sixfold by LXR and RXR ligands in "
        "macrophages. Measured fold, applied to the one existing l11_pltp "
        "supply as baseline times (1 + 5 f), f being the message fraction "
        "with the shared 0.001 U midpoint, so saturating message gives "
        "exactly sixfold. A zero basal supply stays zero; see the module "
        "docstring. Translation, secretion and maturation are absorbed here."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    induction = parameter(5, nonnegative=True)
    induce = control(
        target=supply,
        replace=supply.baseline * (1 + induction * message / (0.001 * U + message)),
    )


vacant, occupied = element = tuple(cell.stock(nucleus, key, U) for key in (
    "pltp_lxre_vacant", "pltp_lxre_lxr_alpha",
))
message, inactive = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "pltp_message", "pltp_inactive_message",
))
supply, = (p for p in transfer.parts if isinstance(p, pt.Synthesis) and p.protein.key == transfer.free.key)
# Available LXR alpha keeps its one policy in l04_mir613. Each stock declared
# here is drawn by a single component, and no other control acts on the PLTP
# supply. T is imported for the U/T flow unit only.
parts: tuple[Component, ...] = (
    PltpElement(free=receptor, vacant=vacant, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l07b_pltp_lxr_binding"),
    PltpOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message).named("l07b_pltp_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_pltp_message_decay"),
    PltpInduction(message=message, supply=supply.produce).named("l07b_pltp_induction"),
)
# Two measured LXREs at one synthetic locus weight each.
start: dict[Stock, Quantity] = {
    vacant: 0.002 * U,
    **{s: 0 * U for s in (occupied, *cytosolic)},
}
