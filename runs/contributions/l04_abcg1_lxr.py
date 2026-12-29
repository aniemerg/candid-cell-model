"""Oxysterol brings LXR alpha onto the ABCG1 gene and raises ABCG1 supply.

Reactome R-HSA-9024386 (release 99, nucleoplasm): oxysterol-induced
binding of NR1H2,3:RXR to the ABCG1 gene. Jakobsson et al. 2009 (Mol
Cell 34:510, PMID 19481530), human macrophages and hepatic cells:
GPS2 facilitates LXR recruitment to an ABCG1-specific promoter and
enhancer unit upon ligand activation, linked to H3K9 demethylation,
and is required for ABCG1 transcription and cholesterol efflux.
ABCG1 differs from ABCA1, where the receptor is on the gene with
corepressor before ligand. No occupancy or rate is in the abstract.

Already present. l08_abcg1 has the ABCG1 monomer, its surface dimer
and sterol exposure to HDL, fed only by an optional pulse with zero
default supply. The ABCA1 gene carries the pre-bound, NCoR-held form
(l04_abca1_ppara, l07_abca1_lxr_ligand). ABCG1 had no gene.

Model. Available LXR alpha (l04_mir613, RXR implicit and permissive
as at ABCA1 and UGT1A3) binds a supplied ABCG1 element only in
proportion to the liganded fraction, read from 24S- and
25-hydroxycholesterol (l06_cyp39a1, l06_ch25h) with the shared 1 U
half response l07_lxr_ugt1a3 assumes. The ligand is read, not
spent, at 0.001 U of gene. The occupied element takes the l04_mnt
Pol II share and its message adds to the one ABCG1 supply of
l08_abcg1 through a saturating delivery.

What limits. Without oxysterol nothing binds, whatever the LXR
amount. With it, LXR alpha is the scarce partner, shared with the
ABCA1 hold, the UGT1A3 element and miR-613 targeting of its
message. More sterol then means more ABCG1 monomer, more surface
dimer and more membrane cholesterol exposed to HDL, drawing ATP and
competing with ABCG4 for the same surface sterol: a feedback from
oxysterol to efflux. Sum the vacant and occupied element.

Assumed. One LXR alpha per element, 1/(U T) open-dependent
encounter and 2 T residence. Delivery adds at most 0.05 U/T with a
0.001 U message midpoint, absorbing translation, ER insertion and
ribosome and SEC61 use, as l07_lxr_ugt1a3 does for UGT1A3. GPS2,
the KDM1A, KDM1B and KDM3A demethylases and LXR beta have no
assigned role here: unknown, not zero, and inside the binding rate.
Total hepatocyte RXRB (PMID 35579278) sets nothing here.
Implemented without a run.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount,
    reads_flow, spend,
)
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l08_abcg1 as pump, transcription as tx, translation as tr
from runs.contributions.l04_mir613 import receptor as lxr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l06_ch25h import ligand as sterol25
from runs.contributions.l06_cyp39a1 import sterol as sterol24
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class LigandedRecruitment(Component):
    source = (
        "R-HSA-9024386; PMID 19481530: LXR is recruited to ABCG1 upon "
        "ligand activation. Open-dependent 1/(U T) encounter scaled by "
        "the liganded fraction, 1 U half response of summed oxysterols "
        "as in l07_lxr_ugt1a3, and 2 T residence. GPS2 implicit."
    )
    receptor: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=association * receptor * ac.recruitable.of(vacant, opened, closed)
        * (first + second) / (half + first + second),
        per_cycle=[spend(1, receptor), spend(1, vacant), form(1, bound)], publish_extent=True,
    )
    leave = cycle(rate=release * bound,
                  per_cycle=[spend(1, bound), form(1, receptor), form(1, vacant)])


class Abcg1Output(MNTTemplate):
    source = (
        "PMID 19481530, direction only: ligand-activated LXR drives "
        "ABCG1 transcription. Occupied elements take the l04_mnt "
        "completion share, with export implicit."
    )


class Abcg1Delivery(Component):
    source = (
        "Lump translation and membrane insertion into the existing "
        "ABCG1 supply of l08_abcg1. Assume a 0.001 U message midpoint "
        "and at most another 0.05 U/T. Not measured."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.05 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "abcg1_lxre", "abcg1_lxr_rxr_oxysterol",
))
message, inactive = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "abcg1_induced_message", "abcg1_inactive_message",
))
# The one owner of ABCG1 supply stays in l08_abcg1.
supply, = (p for p in pump.parts if isinstance(p, pt.Synthesis) and p.protein.key == pump.single.key)
# LXR alpha keeps its one policy in l04_mir613. Every stock declared
# here is drawn by one component.
parts: tuple[Component, ...] = (
    LigandedRecruitment(receptor=lxr, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed,
                        first=sterol24, second=sterol25).named("l04_abcg1_lxr_recruitment"),
    Abcg1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("l04_abcg1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_abcg1_message_decay"),
    Abcg1Delivery(message=message, supply=supply.produce).named("l04_abcg1_induced_delivery"),
)
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U}
