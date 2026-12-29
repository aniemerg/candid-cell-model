"""Drive ACSL1 message from a PPARG:RXRA site that recruits MLL4 or MLL3.

R-HSA-9859188. PMID 16380219 profiled primary human adipocytes during
differentiation and after PPARgamma knockdown to find PPARgamma
responsive genes, and Reactome cites it for ACSL1. PMID 24368734
(mammalian differentiation, already used in l07_kmt2d) supports MLL4
at PPARgamma-bound enhancers with partial MLL3 redundancy. Borrow
direction only, with no fold change.

One ACSL1 element binds the PPARgamma2:RXRalpha pair of
l04_pparg_rxra. The occupied element then holds one assembled KMT2D
or KMT2C WRAD complex, standing for the ASCOM core. Only that state
is productive. NCOA6, PAXIP1, KDM6A and the Mediator subunits listed
for the event are implicit and assumed permissive. No histone
transfer is assigned at this element. The held complex is withheld
from enhancer H3K4 methylation in l07_kmt2d and l07_kmt2c and from
WRAD return.

Output joins the induced ACSL1 message of l04_acsl1_ppara, so decay
and the twofold ceiling on ligase supply stay with their owner and
the PPARA and PPARG inputs share that ceiling. More ACSL1 raises
palmitoyl-CoA from droplet palmitate, at one ATP to AMP each. Compare
a PPARgamma2 pulse at low and high KMT2D. Follow the pair left for
ELOVL3, H3K4me1 and acyl-CoA. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_acsl1_ppara as target, transcription as tx, translation as tr
from runs.contributions import l07_kmt2c as mll3, l07_kmt2d as mll4
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_pparg_rxra import dimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class PairedSite(InhibitorBinding):
    source = (
        "PMID 19043829: the pair fills a DR1 element. Keep the ELOVL3 "
        "values of l04_pparg_rxra, 1/(U T) entry and 0.5/T escape."
    )


class AscomContact(Coactivation):
    source = (
        "PMID 24368734. Assume 1/(U T) capture and 0.5/T release of one "
        "assembled WRAD complex per occupied element, equal for MLL4 and MLL3."
    )


class AscomOutput(MNTTemplate):
    source = (
        "PMID 16380219. Borrow MNT productive weight and rapid export per "
        "element holding ASCOM."
    )


def ascom_message(label: str, message: Stock | None = None):
    """One PPARG:RXRA element holding MLL4 or MLL3, feeding a new or an existing message.

    Assume the DHCR7 template scale of 0.001 U. Occupied states start empty.
    """
    site = cell.stock(nucleus, label + "_pparg_element", U)
    occupied = cell.stock(nucleus, label + "_pparg2_rxra", U)
    made: tuple[Component, ...] = (
        PairedSite(inhibitor=dimer, partner=site, bound=occupied).named(f"l04_{label}_pparg_site"),
        Access(pool=occupied).named(f"l04_{label}_pparg_access"),
    )
    amounts: dict[Stock, Quantity] = {site: 0.001 * U, occupied: 0 * U}
    if message is None:
        message = cell.stock(cytosol, label + "_pparg_induced_mrna", U)
        inactive = cell.stock(cytosol, label + "_pparg_inactive_mrna", U)
        made += (tr.MessageDecay(message=message, inactive=inactive).named(f"l04_{label}_pparg_decay"),)
        amounts.update({message: 0 * U, inactive: 0 * U})
    for key, complex_ in (("kmt2d", mll4.active), ("kmt2c", mll3.active)):
        held = cell.stock(nucleus, f"{label}_pparg2_rxra_{key}", U)
        amounts[held] = 0 * U
        made += (
            AscomContact(reader=complex_, free=occupied, bound=held).named(f"l04_{label}_pparg_{key}"),
            AscomOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=held, message=message).named(f"l04_{label}_pparg_{key}_output"),
        )
    return made, amounts, message


parts: tuple[Component, ...]
start: dict[Stock, Quantity]
# Decay of the induced ACSL1 message stays in l04_acsl1_ppara.
parts, start, _ = ascom_message("acsl1", message=target.message)
