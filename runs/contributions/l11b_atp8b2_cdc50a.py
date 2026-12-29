"""ATP8B2 can finish with CDC50A as well as CDC50B. Build that pair from
the two chains both routes already draw on, and send it to the same
leaflet.

CPX-6302 (Complex Portal, human, ECO:0000353) is ATP8B2 P98198 with
CDC50A Q9NV96, one copy each. The cell already has the sibling complex
CPX-6303, ATP8B2 with CDC50B: l05_atp8b2 runs it from the ER through
COPII to the surface and flips phosphatidylcholine inward, and l11_cdc50b
resolves its assembly from free `er_free_atp8b2` and `er_free_cdc50b`.
What was missing is that the same catalytic subunit also pairs with the
other beta subunit, which is the one most P4-ATPases in this cell use.

Which component is limiting. Both, and each is contested. The CDC50A
chain is the shared `er_available_cdc50a` pool that l08_atp10a declares,
already drawn on by ATP10A and ATP10D assembly under the
`cdc50a_assembly_access` policy, and in the wider family it is the beta
subunit that ATP8A1, ATP8A2, ATP11A, ATP11B, ATP11C and ATP10B are all
named for in this cell. The free ATP8B2 chain is the `er_free_atp8b2`
pool that l11_cdc50b declares and allocates, and this is the direct
competition the question asks about: one ATP8B2 can finish as CPX-6302 or
as CPX-6303, not both, and the two pairings now compete for it under that
pool's existing ceiling. Raising CDC50A at fixed chain therefore moves
ATP8B2 from the CDC50B route to this one, and raising CDC50B does the
reverse, while both draw down the chain that ATP10A and ATP10D also need
a beta for.

What the completed assembly does. The same thing the CDC50B pair does:
inward PC flipping at the plasma membrane. PMC4246107 (HeLa surface
biotinylation with fluorescent phospholipid uptake) is the basis
l05_atp8b2 cites for surface ATP8B2 flipping PC, and PMID 25947375 is
the companion CDC50A-dependent result l08_atp10a cites for ATP10A. The
flip is written with the SurfaceFlip component of l05_atp8b2 reused
unchanged, so this pump moves units out of the shared `outer_pc` leaflet
into `inner_pc` on the same terms as ATP8B2:CDC50B, ATP10A and ATP10D,
spending one ATP and releasing one ADP and one phosphate per lipid. The
outer leaflet is the stock ABCA1 outward transfer (l09_abca1), ABCB4
(l04_abcb4_ppara), the scramblases (l01_ano3, l08_ano4) and secreted
PLA2 (l10b_spla2_pc) all read or spend, so more of this complex means
less outer PC for them; that pool had no allocation policy for its
several spenders, and this change adds one in its owner l05_atp8b2.

Quantities. Measured: none. CPX-6302's four references (PMID 27458383,
PMID 20961850, PMID 30509129, PMID 26567335) establish the interaction
and its evidence code, not kinetics, and the Complex Portal entry gives
only 1:1 stoichiometry, which is what is used. Borrowed, all from the
existing family routes so no paralog is given an advantage the evidence
does not support: the 1/(U T) ER pairing of FlippaseAssembly in
l08_atp10a, the l11_copii Budding rates for export, the SurfaceFlip 0.5/T
surface arrival and 1/(U U T) flip activity with one ATP per PC, and the
10 T surface lifetime used for ATP8B2 and ATP10A. Assumed: that the
CDC50A pair traffics and flips like the CDC50B pair -- no comparison of
the two betas' effect on ATP8B2 activity is available, and treating them
as equal is what makes the competition for the chain a fair test rather
than a built-in preference. Limiting cases: pairing is written as
irreversible, as in l08_atp10a and l11_cdc50b, so an assembled pump never
gives its beta subunit back; the unpaired chains are retired by their own
owners at the orphan rate l11_cdc50b sets; no substrate besides PC is
resolved, although P4-ATPases of this clade are not strictly
PC-specific; and l05_atp8b2 keeps its separate effective supply of
preassembled ATP8B2:CDC50B, which its own notes mark as a background to
omit when comparing resolved assembly, so leave it at zero for that
comparison. Implemented without execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_copii as coat
from runs.contributions.l05_atp8b2 import SurfaceFlip, inner, outer
from runs.contributions.l08_atp10a import FlippaseAssembly, partner as cdc50a
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cdc50b import two as free_atp8b2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class BetaChoiceAssembly(FlippaseAssembly):
    source = (
        "CPX-6302 (ECO:0000353), one ATP8B2 with one CDC50A. Reuse the "
        "1/(U T) ER pairing of l08_atp10a unchanged, so this pairing "
        "and the CPX-6303 pairing in l11_cdc50b encounter the free "
        "ATP8B2 chain on identical terms and the outcome is set by how "
        "much of each beta subunit is present. Irreversible, as both "
        "of those routes assume: the heterodimer is stable through "
        "trafficking and no unpaired export is allowed. No evidence "
        "distinguishes the two betas' affinity for ATP8B2."
    )


# One ATP8B2 and one CDC50A in every state through to retirement.
er, loaded, outbound, golgi, active = (
    cell.stock(cytosol, stage + "_atp8b2_cdc50a", U)
    for stage in ("er", "copii", "outbound", "golgi", "surface")
)
parts: tuple[Component, ...] = (
    BetaChoiceAssembly(catalytic=free_atp8b2, partner=cdc50a,
                       assembled=er).named("l11b_atp8b2_cdc50a_assembly"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l11b_atp8b2_cdc50a_export"),
    SurfaceFlip(golgi=golgi, active=active, outer=outer, inner=inner, atp=atp_c,
                adp=adp_c, pi=phosphate_c).named("l11b_atp8b2_cdc50a_flip"),
    degradation(active, 0.1 / T, source=(
        "Borrow the 10 T surface lifetime l05_atp8b2 assumes for ATP8B2:CDC50B "
        "and l08_atp10a for ATP10A:CDC50A. The beta subunit is retired with "
        "the pump; no recovery of either chain is modeled.")),
)
# Silent until free ATP8B2 and CDC50A are both supplied by their owners.
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, loaded, outbound, golgi, active)}
