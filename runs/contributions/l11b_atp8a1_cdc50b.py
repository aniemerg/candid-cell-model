"""ATP8A1 built on CDC50B instead of CDC50A, from a chain pool the
CDC50A pairing can also draw on, flipping PS into the same leaflet.

CPX-6286 (Complex Portal, human, ECO:0000353) is ATP8A1 Q9Y2Q0 with
CDC50B Q3MIR4, one copy each. The cell has the CDC50A form: l08_atp8a1
runs an endosomal ATP8A1:CDC50A pump that flips phosphatidylserine from
the recycling endosome lumen to the cytosolic leaflet and so recruits
EHD1, borrowing the POPS apparent Km of 111 micromolar from PMID 31416931
(one of this complex's own references) under an assumed 1 mM per U
assay-equivalent lipid exposure. That complex is supplied finished. This
change declares the free ATP8A1 chain, builds the CDC50B pair from it and
the shared CDC50B pool, and gives the pair the same transport.

Which component is limiting, and what competes for it. CDC50B. It is the
`er_free_cdc50b` pool that l11_cdc50b declares, supplies, retires and
allocates under `cdc50b_er_assembly_access`, and two pump chains already
draw on it there: ATP8B1, whose pair is exported and delivered to the
surface, and ATP8B2, whose pair feeds the PC flipping of l05_atp8b2. This
pairing is the third demand on one beta subunit, so at fixed CDC50B more
ATP8A1 means fewer finished ATP8B1 and ATP8B2 pumps and less PC flipped
inward at the surface, while the phosphatidylserine route gains. The
ATP8A1 chain itself is the other limit, and the competing assembly for it
is the CDC50A pairing: l08_atp8a1 still supplies its complex as a finished
pulse rather than from chains, so that demand is not yet resolved and the
two betas do not yet compete for ATP8A1 the way they do for ATP8B2 in
l11b_atp8b2_cdc50a. Resolving it is a one-component addition for whoever
next owns that module, and the free chain this change declares is what it
would draw on.

What the completed assembly does. The same transport as the CDC50A form,
written separately so the EHD1 recruitment is not duplicated: it moves one
unit per cycle from the shared `endosomal_lumenal_ps` pool to
`endosomal_cytosolic_ps`, spending one ATP and releasing one ADP and one
phosphate. The lumenal pool is contested -- ATP11B, ATP8A2, ATP9A and the
CDC50A form of ATP8A1 all draw on it, and it had no allocation policy for
those simultaneous draws, so this change adds one in its owner
l11_atp11b. The exposed leaflet is the signal the existing EHD1 step in
l08_atp8a1 reads without depleting, so a pump assembled here raises
membrane EHD1 through machinery that is already there. Compare membrane
EHD1, surface PC flipping and lumenal PS at matched chains as CDC50B is
divided between the three pumps.

Quantities. Measured and transferred with its context: the 111 micromolar
POPS apparent Km of PMID 31416931, through the 0.111 U conversion
l08_atp8a1 already made, with the same caveat that membrane mole
fractions and enzyme mass per U are unknown and the mass-normalised
ATPase Vmax is not converted. The complex's other references (PMID
27458383, PMID 20961850, PMID 30509129) establish the interaction and its
ECO:0000353 evidence code, not kinetics. Borrowed: the ATP midpoint of
0.73 U and the 1/T maximal turnover l08_atp8a1 takes from ATP11B; the
1/(U T) ER pairing of l08_atp10a; the l11_copii Budding and post-Golgi
dispatch rates; the 10 T pump lifetime used across this family; and the
0.2/T orphan-chain loss l11_cdc50b assumes for unpaired pump subunits.
Assumed: that the CDC50B pair traffics and flips like the CDC50A pair.
No comparison of the two betas on ATP8A1 is available, and treating them
alike is what makes the competition for CDC50B a fair test rather than a
built-in preference; it is the main replaceable approximation here.

Conflicting evidence, found while implementing the sibling CPX-6306 and
recorded here rather than resolved. PMID 20947505 (van der Velden et al.,
J Biol Chem 2010;285:40088-96) reports that ATP8B1 and ATP8B2
co-immunoprecipitated with both CDC50A and CDC50B, whereas ATP8B4, ATP8A1
and ATP8A2 associated only with CDC50A, and that ATP8A1 and ATP8A2
translocated out of the ER on CDC50A but not CDC50B coexpression. Taken
alone that says this complex should not form. The Complex Portal curates
CPX-6286 as a physical-interaction complex from a set that includes PMID
20961850 (Bryde et al., J Biol Chem 2010;285:40562-72), whose conclusion
is that each human CDC50 protein binds multiple class-1 P4-ATPases and
that a CDC50 subunit is required for ER export in every case examined.
The two are not reconciled. This file follows the curated complex, which
was the assignment; a reader should weigh that note before treating the
route as established, and setting the ATP8A1 chain supply to zero -- its
default -- removes it. See l11b_atp8b4_cdc50b for the same conflict.
Limiting cases: pairing is irreversible, as in l08_atp10a, l11_cdc50b and
l11b_atp8b2_cdc50a, so an assembled pump never returns its beta subunit;
the post-Golgi step is read as dispatch to the recycling endosome rather
than to the plasma membrane, which is where l08_atp8a1 puts this pump and
is why the generic component's name should not be read literally here;
and only PS is resolved, with PE left to ATP11B as l08_atp8a1 also does.
Implemented without execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l11_copii as coat
from runs.contributions.l08_atp10a import FlippaseAssembly
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_atp11b import exposed_ps, ps
from runs.contributions.l11_cdc50b import beta as free_cdc50b
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaBAssembly(FlippaseAssembly):
    source = (
        "CPX-6286 (ECO:0000353), one ATP8A1 with one CDC50B. Reuse the "
        "1/(U T) ER pairing of l08_atp10a unchanged, so this pairing "
        "meets the shared CDC50B pool on the same terms as the ATP8B1 "
        "and ATP8B2 pairings of l11_cdc50b and the outcome is set by "
        "how much of each pump chain is present. Irreversible, with no "
        "unpaired export, as those routes assume."
    )


class EndosomalPsFlip(Component):
    source = (
        "PMID 31416931 human ATP8A1-CDC50A with POPS apparent Km 111 "
        "micromolar, taken as the 0.111 U l08_atp8a1 already derived "
        "under an assumed 1 mM per U assay-equivalent exposure. Borrow "
        "its ATP midpoint of 0.73 U and 1/T maximal turnover from "
        "ATP11B, one ATP per PS, water and protons buffered. Written "
        "as its own component rather than by reusing "
        "RecyclingEndosome, because that component also carries the "
        "EHD1 recruitment, which has one owner in l08_atp8a1 and must "
        "not be duplicated: this pump feeds the exposed leaflet that "
        "the existing recruitment reads. PE is left to ATP11B. No "
        "effect of the beta subunit on turnover is claimed."
    )
    pump: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    km = parameter(0.111 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    flip = cycle(
        rate=turnover * pump * lumen / (km + lumen) * atp / (atp + 0.73 * U),
        per_cycle=[move(1, lumen, exposed), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


# One ATP8A1 and one CDC50B in every state through to retirement.
chain, er, loaded, outbound, golgi, active = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_free_atp8a1", "er_atp8a1_cdc50b", "copii_atp8a1_cdc50b",
        "outbound_atp8a1_cdc50b", "golgi_atp8a1_cdc50b", "endosomal_atp8a1_cdc50b",
    )
)
parts: tuple[Component, ...] = (
    BetaBAssembly(catalytic=chain, partner=free_cdc50b,
                  assembled=er).named("l11b_atp8a1_cdc50b_assembly"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l11b_atp8a1_cdc50b_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=active).named("l11b_atp8a1_cdc50b_delivery"),
    EndosomalPsFlip(pump=active, lumen=ps, exposed=exposed_ps, atp=atp_c, adp=adp_c,
                    pi=phosphate_c).named("l11b_atp8a1_cdc50b_flip"),
    synthesis(chain, 0 * U / T, source=(
        "Optional folded ATP8A1 chain. Zero by default: no translation of it "
        "exists to reuse, and no abundance accompanied this complex. The "
        "CDC50A pairing of l08_atp8a1 can draw on this same pool once it is "
        "resolved from chains.")),
    degradation(chain, 0.2 / T, source=(
        "Assume a 5 T orphan lifetime for the unpaired chain, half the 10 T "
        "pump lifetime, following the orphan convention of l11_cdc50b.")),
    degradation(active, 0.1 / T, source=(
        "Borrow the 10 T endosomal pump residence l08_atp8a1 takes from "
        "ATP11B. The beta subunit is retired with the pump.")),
)
# Silent until the ATP8A1 chain and CDC50B are both supplied by their owners.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(chain))
