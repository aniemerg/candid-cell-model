"""P58546 MTPN (myotrophin, V-1). The limiting subunit it holds is the
CapZ heterodimer, which it keeps off barbed ends.

GO:0008290, part of the F-actin capping protein complex, is IDA from
PMID 16895918, the work showing that V-1 binds capping protein and
blocks its capping activity. UniProt's function lead, a role in
regulating actin filament growth, follows from that. PMID 10329199
is the cell size work behind GO:0008361 and PMID 20625546 a later
report; neither gives a rate.

Coded here: one myotrophin holds one soluble CapZ heterodimer, taken
from the CAPZA2:CAPZB dimer of l12_capza2 and the CAPZA1:CAPZB dimer
of l01_capza1, using the contact class and rates that l12_cracd_capza2
established for CRACD on the same two dimers. Only soluble dimer is
bound, so a cap already on an end releases at its own rate first.

What responds: a held dimer cannot take a vacant barbed end, so ends
stay open longer for the formin, Ena/VASP and CapG routes that read
them, and the three sequestering partners this cell now has, CRACD,
CapZIP and myotrophin, compete for the same two dimers. Myotrophin is
also held away from nothing else here: its nuclear and perinuclear
pools and the NF-kappaB role reported for it are not modelled.

Assumed: one myotrophin per dimer, equal affinity for the two alpha
forms, and the 1/(U T) capture with 0.5/T escape that l12_rcsd1 and
l12_cracd_capza2 assume. The measured 1:1 stoichiometry is the
record's; the rates are not. Whether a held dimer can still reach an
end at reduced efficiency is unknown here, not zero: the hold is
complete while it lasts. Myotrophin is absent by default.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_capza1 import dimer as dimer_one
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capza2 import dimer
from runs.contributions.l12_cracd_capza2 import CappingInhibition
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MyotrophinHold(CappingInhibition):
    source = (
        "PMID 16895918, V-1 binding capping protein and inhibiting it. "
        "Assume one myotrophin per soluble dimer of either alpha form "
        "with the l12_cracd_capza2 values of 1/(U T) capture and 0.5/T "
        "escape. The 1:1 contact is measured; the rates are assumed."
    )


mtpn = cell.stock(cytosol, "available_mtpn", U)
held_two = cell.stock(cytosol, "mtpn_capza2_capzb", U)
held_one = cell.stock(cytosol, "mtpn_capza1_capzb", U)
parts: tuple[Component, ...] = (
    Access(pool=mtpn).named("l02_available_mtpn_access"),
    MyotrophinHold(receptor=mtpn, sites=dimer, occupied=held_two).named("l02_mtpn_capza2_hold"),
    MyotrophinHold(receptor=mtpn, sites=dimer_one, occupied=held_one).named("l02_mtpn_capza1_hold"),
    # Spontaneous escape and the CARMIL1-driven exchange of l02b_carmil1_capz
    # both spend the held CAPZA2 complex. One policy, here with its owner.
    Access(pool=held_two).named("l02_mtpn_capza2_held_access"),
    synthesis(mtpn, 0 * U / T, source="Conditional cytosolic myotrophin cohort. Assumed."),
    degradation(mtpn, 0.05 / T, source="Assume a 20 T free lifetime. Not measured."),
)
# Each held state counts one myotrophin and one of each CapZ chain.
# Vary myotrophin at matched CRACD and CapZIP and compare capped ends
# with the free dimers left to each partner.
start: dict[Stock, Quantity] = {mtpn: 0 * U, held_two: 0 * U, held_one: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_mtpn = measured_lifetime("MTPN", mtpn)
parts = life_mtpn.renew(parts)
start.update(life_mtpn.start)
