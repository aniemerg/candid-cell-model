"""PMID 9989795 reports human fibroblast c-MYB effects on both
collagen I promoters and binding to a COL1A2 promoter fragment.
Follow the direct alpha2 arm at matched alpha1 input. Assume a
permissive fibroblast pulse of existing nuclear MYB without airway
sites. No B-MYB substitution or requirement for TGF-beta signaling.

Use 0.0005 U COL1A2 promoter so maximal template weight remains
0.001 U. At fixed FLI1 vary MYB and compare LARP6 engagement and
two-alpha1:one-alpha2 assembly. Count the same promoter across
free, FLI1, primed FLI1 and MYB states. Bound MYB remains until
dissociation. Existing free template still produces basal message.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_fli1 import ac, tx, site, second, RemodelerAccess
from runs.contributions.l07_mybtap import myb
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis


class CollagenMybContact(PromoterBinding):
    source = (
        "Assume FLI1 and MYB occupancy exclude each other at the "
        "promoter level, without requiring overlapping DNA motifs. "
        "Borrow AFP accessibility and 2 T residence."
    )


class CollagenMybOutput(Component):
    source = (
        "PMID 9989795 promoter reporters rose 6-10 fold. Assume only "
        "twofold relative to free endogenous promoter. Reuse implicit "
        "export and maturation into the same translation-ready message."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    transcribe = flow(source=external("implicit_nucleotides"), target=message,
                      rate=gain * ac.elongation.turnover * productive * occupied / (actb + aldh2 + 1 * U),
                      publish_total=True)


bound = cell.stock(nucleus, "col1a2_c_myb", U)
parts: tuple[Component, ...] = (
    synthesis(myb, 0 * U/T, source="Optional nuclear c-MYB supply independent of the airway pulse."),
    RemodelerAccess(pool=myb).named("nuclear_c_myb_access"),
    RemodelerAccess(pool=site).named("col1a2_site_access"),
    CollagenMybContact(free=myb, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    CollagenMybOutput(productive=ac.productive, actb=tx.actb_available,
                      aldh2=tx.aldh2_available, occupied=bound, message=second[1]),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
