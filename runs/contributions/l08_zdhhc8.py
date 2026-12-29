"""Declare ZDHHC8 itself and split its acyl transfer into the two
half-reactions, so the ABCA1 tetramer's palmitates come off a real
acyl-enzyme instead of straight off the shared palmitoyl-CoA pool.

R-HSA-5682084 (Reactome human release 99, in R-HSA-8963896 HDL assembly)
is "ZDHHC8 transfers PALM from PALM-CoA to ABCA1 tetramer", with ABCA1
O95477 as input and output and the event referencing PMID 19556522.

What the cell already had, and why this is not a repeat. The acceptor
side of this very event is implemented: l11b_abca1_palmitoyl_tetramer
builds the fourfold palmitoylated chain, assembles the tetramer, exports
it through COPII and delivers it to the `surface_active_abca1` cohort
l09_abca1 reads. What it does not have is the enzyme. That module spends
palmitoyl-CoA directly in the transfer step and reads an effective
`er_active_zdhhc8` activity pool, saying in its own note that the pool
"stands in for it and absorbs its localisation, its own palmitoylation
cycle and any additional transferase acting on these sites. Replace it
with a declared ZDHHC8 when one is added." This is that replacement, and
the step it adds is distinct: the enzyme's own acylation.

The molecular form. DHHC enzymes are not simple bridges. They acylate
themselves first, on the cysteine of the DHHC motif in the cytosolic
DHHC-cysteine-rich domain, forming a thioester-linked acyl-enzyme, and
only then hand the chain to the substrate cysteine: a two-step ping-pong,
measured for DHHC2 and DHHC3 by Jennings & Linder, J Biol Chem
2012;287:7236-45 (PMID 22247542), who isolate the autoacylated enzyme and
show the two half-reactions have separable acyl-CoA preferences. So here
ZDHHC8 (UniProt Q9ULC8) is held in two pools, apo and palmitoylated, and

  palmitoyl-CoA + ZDHHC8        -> palmitoyl-ZDHHC8 + CoA   (autoacylation)
  4 palmitoyl-ZDHHC8 + ABCA1    -> 4xPALM-ABCA1 + 4 ZDHHC8  (transfer, in
                                                             l11b)

with the four sites of PMID 19556522 (Singaraja et al., Circ Res
2009;105:138-47, measured: Cys-3, Cys-23, Cys-1110 and Cys-1111, robustly
palmitoylated, DHHC8 the transferase, loss of the sites reducing both
plasma-membrane ABCA1 and efflux to apolipoprotein A-I) now requiring four
loaded enzymes per chain rather than four free palmitoyl-CoA. The exact
residue number of the DHHC cysteine in Q9ULC8 is not asserted here; only
that there is one, from the domain annotation.

What another component sees. Two things, and the first is live by default
while the second is conditional, as it already was. (1) The enzyme's own
cycle debits `palmitoyl_coa` and credits `coa` on its own, so DBI, CPT1,
ceramide synthase and HHAT see a standing claim on the acyl-CoA pool from
a transferase that is loaded whether or not ABCA1 is being made; slow
thioester hydrolysis returns the chain to the free `palmitate` pool of
l05_pnpla2 rather than destroying it, so the material is followed, and the
small net drain this leaves is the futile arm of the cycle. (2) When the
ABCA1 chain is supplied, the palmitates it receives are now limited by how
much loaded enzyme exists, so starving palmitoyl-CoA reaches surface ABCA1
through the enzyme rather than through the acceptor step directly, and the
transfer returns apo enzyme to be reloaded, which is the catalyst
retention the single-step form only approximated.

Where the step was placed, and why not the delivery rate. PMID 19556522
reports palmitoylation as required for ABCA1 to reach the plasma membrane,
so the faithful placement is upstream of surface delivery. That is where
l11b already put it: only the palmitoylated, assembled particle is budded
and delivered, so on that route delivery is already gated by this
modification, and this change puts a declared enzyme in front of the gate.
The other route is left alone deliberately. l04_mir144 owns a second,
translation-driven path -- `abca1_message` through `abca1_er` and COPII to
the same `surface_active_abca1` cohort -- and it carries no modification
step, so unpalmitoylated ABCA1 still reaches the surface there. Making
that budding depend on this enzyme would be the faithful reading of PMID
19556522, but it would take over another owner's delivery step and make
the surface cohort of a comparison written about message availability and
miR-144 occupancy depend on a transferase abundance that is assumed here,
and it would spend a second set of palmitates on chains l11b is not
counting. So the owner's rate is not re-routed; the remaining
simplification is recorded here instead, and whoever resolves the two ER
ABCA1 forms into one can gate it then.

Quantities. Measured: the four acceptor cysteines (PMID 19556522) and the
ping-pong mechanism with an isolable acyl-enzyme (PMID 22247542, for
DHHC2/DHHC3, not for ZDHHC8 -- borrowed as mechanism). Borrowed: the
transfer scale and the 20 T active residence from the other transferases
in this cell. Assumed: the abundance, the autoacylation and hydrolysis
rates, and that all of ZDHHC8 here is competent and ER-facing. PMID
22247542 reports low-micromolar palmitoyl-CoA affinities for those
enzymes; this cell has no concentration scale, so the 1 U half-saturation
below is an illustrative stand-in and not that number converted. The
effective synthesis absorbs ZDHHC8 transcription, translation, membrane
insertion and trafficking, none of which are represented; degradation acts
only on the apo pool, so loss of loaded enzyme is absorbed into hydrolysis
followed by that term. Implemented without execution on the illustrative
U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Autoacylation(Component):
    source = (
        "PMID 22247542 (Jennings & Linder, J Biol Chem 2012;287:7236-45): "
        "DHHC acyltransferases acylate their own DHHC-motif cysteine "
        "first and transfer from that thioester, a ping-pong mechanism "
        "whose acyl-enzyme can be isolated. Measured for DHHC2 and "
        "DHHC3; borrowed here as the mechanism for ZDHHC8 (Q9ULC8), for "
        "which no kinetics are available. One palmitate per enzyme, one "
        "CoA released, the enzyme conserved between the two pools. "
        "Assume 1/(U T) loading at unit apo enzyme with a 1 U "
        "palmitoyl-CoA half-saturation: the paper's low-micromolar "
        "affinities cannot be carried onto this unit scale, so the "
        "saturation term marks that the donor saturates, not at what "
        "concentration. The denominator cannot vanish."
    )
    apo: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    acylate = cycle(rate=loading * apo * donor / (donor + half),
                    per_cycle=[move(1, apo, loaded), move(1, donor, released)],
                    publish_extent=True)


class ThioesterLoss(Component):
    source = (
        "The acyl-enzyme is stable enough to isolate (PMID 22247542) but "
        "not permanent, and no substrate-free fate for it is reported. "
        "Assume slow hydrolysis at 0.1/T, a 10 T loaded lifetime, "
        "returning the enzyme to the apo pool and the chain to the free "
        "palmitate pool of l05_pnpla2 rather than discarding it. Water "
        "buffered. With no acceptor present this is a futile cycle whose "
        "net cost is one palmitoyl-CoA to one CoA plus one free "
        "palmitate per turn; that drain is the limiting case to watch, "
        "and the rate is the replaceable quantity in it."
    )
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    hydrolysis = parameter(0.1 / T, nonnegative=True)
    release = cycle(rate=hydrolysis * loaded,
                    per_cycle=[move(1, loaded, apo), form(1, acid)],
                    publish_extent=True)


# Apo and palmitoylated ZDHHC8. One palmitate per loaded enzyme; the two
# pools together are the enzyme's abundance. Owned here: declaration,
# starting amount and allocation. l11b_abca1_palmitoyl_tetramer imports
# both and spends four loaded enzymes per ABCA1 chain, returning apo.
apo = cell.stock(cytosol, "er_zdhhc8", U)
loaded = cell.stock(cytosol, "er_palmitoyl_zdhhc8", U)
parts: tuple[Component, ...] = (
    # Autoacylation competes with turnover on the apo pool; the ABCA1
    # transfer in l11b competes with hydrolysis on the loaded pool.
    Access(pool=apo).named("l08_zdhhc8_apo_access"),
    Access(pool=loaded).named("l08_zdhhc8_loaded_access"),
    Autoacylation(apo=apo, donor=acyl_c, loaded=loaded,
                  released=coa).named("l08_zdhhc8_autoacylation"),
    ThioesterLoss(loaded=loaded, apo=apo,
                  acid=palmitate).named("l08_zdhhc8_thioester_loss"),
    synthesis(apo, 0.05 * U / T, source=(
        "Assume production balancing the 1 U starting pool, the convention "
        "this cell uses for the other transferases (l11_zdhhc22). No ZDHHC8 "
        "translation exists to reuse and no abundance accompanied the event, "
        "so this absorbs transcription, translation, membrane insertion and "
        "delivery to the ER-facing compartment.")),
    degradation(apo, 0.05 / T, source=(
        "Borrow the 20 T active residence assumed for the other ZDHHC "
        "entries here. Applied to the apo form only, so loaded enzyme is "
        "retired through hydrolysis first and its palmitate is returned.")),
)
start: dict[Stock, Quantity] = {apo: 1 * U, loaded: 0 * U}
