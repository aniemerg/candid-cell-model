"""An LXRE arm makes the PLTP supply follow the receptor.

Reactome R-HSA-9624365 (release 99): expression of PLTP regulated by
NR1H2 or NR1H3. Measured:
- Mak et al. 2002 (J Lipid Res 43:2037, PMID 12454263): PLTP is
  identified as an LXR target gene, with apoE an FXR target,
  revealing overlapping targets for the two receptors.
- Laffitte et al. 2003 (Mol Cell Biol 23:2182, PMID 12612088): the
  phospholipid transfer protein gene is a liver X receptor target,
  expressed by macrophages in atherosclerotic lesions.
- Herzog et al. 2007 (PMID 17684114) makes NRIP1 required for LXR to
  regulate hepatic metabolism, as at the SREBF1 and FASN elements.
No element position, occupancy, fold change or rate is given.

What this adds. l11_pltp carries secreted PLTP as an optional supply
with a 20 T loss, transferring vesicle PE onto the HDL pool that
ILDR1 senses, and l08_pltp_abca1 holds it at surface ABCA1 for
efflux. The supply had no regulator. This file gives it one, through
the same LXRE arm the SREBF1 and FASN genes now carry.

How it works, and what the fixed rate absorbed. As in l04_nop2_npm1,
the existing supply is made responsive rather than replaced: the
element's message raises it above its baseline, so the fixed rate
keeps whatever LXR-independent secretion there is. A new promoter
cohort with its own translation would have duplicated the protein's
one source.

Reused stocks and classes. Available LXR alpha is the pool of
l04_mir613 and the cofactor is the PGC-1alpha with NRIP1 set of
l07_srebf1, with their policies in those files. The binding, cofactor
and output classes are those of l04_srebf1_lxr, unchanged, since the
event is the same complex on another gene.

Model. Supply 0.001 U of PLTP promoter equivalents. One LXR alpha
takes the element, one cofactor set joins it, and only the
coactivated state transcribes, at the background completion share.
A saturating control then adds at most another 0.05 U/T to the
existing supply, with a 0.001 U message midpoint.

What changes. With the receptor and its cofactor present, secreted
PLTP rises, so more vesicle PE is carried onto HDL and more HDL is
briefly engaged and so unavailable to ILDR1 signalling, and more
PLTP is held at surface ABCA1, where it drives phosphatidylcholine
and sterol efflux onto the same particles. Since the same receptor
pool also drives the ABCG1 element, a sterol pulse now raises
cholesterol efflux and the transfer protein that remodels the
acceptor together. Each element occupied withholds one receptor from
the ABCA1 hold and the UGT1A3, ABCG1, SREBF1 and FASN elements, and
one cofactor set from RORA exchange. Sum the vacant, occupied and
coactivated states for the element.

Assumed. As in l04_srebf1_lxr: one receptor and one cofactor set per
element, the 0.001 U locus weight, open-dependent 1/(U T) encounter
with 2 T residence, no ligand gate, and silence without the
cofactor. The 0.05 U/T increment and the midpoint are the delivery
scale used for the ABCG1 supply, not a measured induction. NR1H2 and
RXRB have no pools and the single LXR alpha pool stands for the
alternatives, unknown rather than zero. Implemented without a run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l11_pltp as transfer, transcription as tx, translation as tr
from runs.contributions.l04_mir613 import receptor as lxr
from runs.contributions.l04_srebf1_lxr import CofactorJoining, LxreBinding, LxreOutput
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebf1 import cofactors
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class PltpDelivery(Component):
    source = (
        "Lump translation and secretion into the existing PLTP supply of "
        "l11_pltp, which absorbs the LXR-independent part. Assume a "
        "0.001 U message midpoint and at most another 0.05 U/T, the "
        "delivery scale used for the ABCG1 supply. Not measured."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.05 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


vacant, occupied, coactivated = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "pltp_lxre", "pltp_lxr_rxr", "pltp_lxr_nrip1_set",
))
message, inactive = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "pltp_induced_message", "pltp_inactive_message",
))
# The one owner of PLTP supply stays in l11_pltp; this module only makes
# it responsive. LXR alpha keeps its one policy in l04_mir613 and the
# cofactor set its own in l07_srebf1. Release and cofactor joining draw
# the occupied element, owned here.
supply, = (p for p in transfer.parts if isinstance(p, pt.Synthesis) and p.protein.key == transfer.free.key)
parts: tuple[Component, ...] = (
    LxreBinding(free=lxr, vacant=vacant, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l04_pltp_lxr_binding"),
    CofactorJoining(reader=cofactors, free=occupied,
                    bound=coactivated).named("l04_pltp_lxr_cofactor"),
    LxreOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=coactivated, message=message).named("l04_pltp_lxre_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_pltp_message_decay"),
    PltpDelivery(message=message, supply=supply.produce).named("l04_pltp_induced_delivery"),
    RemodelerAccess(pool=occupied).named("l04_pltp_lxr_access"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, occupied: 0 * U, coactivated: 0 * U,
    **{s: 0 * U for s in cytosolic_states},
}
