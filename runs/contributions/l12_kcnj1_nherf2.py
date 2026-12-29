"""UPB-P48048-Q15599. NHERF2 with active SGK1 keeps ROMK at the apical surface.

PMID 14623317 (Palmada et al. 2003, Biochem Biophys Res Commun
311:629; Xenopus oocytes, pull-downs). SGK1 raises ROMK1 surface
protein and potassium current only with NHERF2. SGK1 binds the second
PDZ domain of NHERF2. Removing that domain or the PDZ-binding motif
of ROMK1 abolishes the effect.

Apical NHERF2 of l12_nherf2 anchors an unmarked apical ROMK tetramer
of l08_nkcc2 when active SGK1 of l08_sgk1 is present. The kinase is
read as a required partner and kept. An anchored channel conducts
like an unmarked one and is outside surface retirement until NHERF2
lets go, so surface ROMK rises with NHERF2 and SGK1 together and
with neither alone.

Another component sees more luminal potassium return for NKCC2 and
less apical NHERF2 for NHE3 clustering and LPAR2. Compare total
surface ROMK and potassium recycling across NHERF2 at fixed SGK1,
and across SGK1 at fixed NHERF2. The abstract does not separate
faster delivery from slower removal. Retention is chosen because it
reuses the one surface stock and adds no second ROMK supply.
Anchoring of Ser44-marked tetramers (l07_romk_sgk) is unknown here,
not zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l08_nkcc2 as tal
from runs.contributions.l08_sgk1 import active
from runs.contributions.l12_nherf2 import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PdzRetention(Component):
    source = (
        "PMID 14623317, qualitative. No rate, affinity or "
        "stoichiometry was taken from it. One NHERF2 per tetramer "
        "is assumed, with 1/(U² T) capture in channel, scaffold and "
        "active SGK1 and 2 T residence, on the illustrative U, T "
        "scale. Full protection from the 0.1/T surface retirement "
        "of l08_nkcc2 while anchored is a replaceable limiting case."
    )
    channel: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    anchor = cycle(rate=capture * channel * scaffold * kinase,
                   per_cycle=[move(1, channel, held), spend(1, scaffold)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, channel), form(1, scaffold)])


class AnchoredReturn(tal.PotassiumReturn):
    source = (
        "Borrow the unmarked ROMK current of l08_nkcc2 unchanged: "
        "proton and PIP2 gating at 1 U midpoints, clamped voltage "
        "and 0.4/(U T) permeability. No gain per channel is assumed."
    )


held = cell.stock(cytosol, "apical_romk_tetramer_nherf2", U)
parts: tuple[Component, ...] = (
    PdzRetention(channel=tal.romk, scaffold=adaptor, kinase=active,
                 held=held).named("l12_kcnj1_nherf2_retention"),
    AnchoredReturn(channel=held, internal=tal.potassium_in, tubular=tal.k, protons=tal.h_in,
                   lipid=tal.pip2).named("l12_kcnj1_nherf2_current"),
)
# Surface ROMK is unmarked, Ser44-marked and anchored tetramers. Each
# anchored unit counts one tetramer and one NHERF2.
start: dict[Stock, Quantity] = {held: 0 * U}
