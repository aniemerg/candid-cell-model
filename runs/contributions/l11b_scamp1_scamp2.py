"""SCAMP1 takes SCAMP2 out of the NHE5 adaptor pool.

CORUM-1695 asks which step in post-Golgi vesicle-mediated transport
depends on the SCAMP1-SCAMP2 assembly and how competition for a subunit
changes the downstream reaction.

Source. CORUM-1695 lists a SCAMP1-SCAMP2 complex of SCAMP1 O15126 and
SCAMP2 O15127 with PMID 9224770, annotated to GO:0006892 post-Golgi
vesicle-mediated transport and GO:0016192 vesicle-mediated transport
from the same paper. CORUM does not resolve the active stoichiometry,
so one SCAMP1 per SCAMP2 is assumed here. Measured support for that
choice, not proof of it: the two subunits are present at near-equimolar
abundance in primary human hepatocytes, 2.43e+05 and 2.48e+05 copies per
cell (Niu et al. 2022, PMID 35579278, EV2 Tab3 rows 2195 and 2196,
estimated median of 3; whole-cell, with compartment, ploidy and active
fraction unknown, so neither number is mapped onto U).

The step that depends on it, and the competition. The post-Golgi step
already in this cell that uses a free SCAMP is l01_nhe5: its NheTraffic
spends `available_scamp2` to bind recycling NHE5, then delivers the pair
to the surface in an ARF6-dependent step (Q14940, PMID 19276089), where
SurfaceExchange runs Na+/H+ exchange against the sodium and proton pools
shared with the Na/K pump (l10_nak) and MCT1 (l10_mct1), returning the
adaptor each time. SCAMP2 is therefore a subunit two assemblies want.
This file adds the second claim on it: free SCAMP1 and free SCAMP2
associate reversibly into the CORUM complex, and while they are paired
the SCAMP2 is not available as an NHE5 adaptor. The downstream reaction
that changes is surface Na+/H+ exchange: more SCAMP1 means less free
adaptor, less NHE5 delivered, and less proton extrusion per unit of
recycling carrier, with no change to NHE5 itself. Removing SCAMP1
releases the subunit again, since the association is reversible and both
subunits are conserved in the pair.

Ownership and conservation. SCAMP1 and the heterodimer are declared,
started and given turnover here; `available_scamp2` keeps its
declaration, starting amount and NHE5 policy in l01_nhe5, which is also
where this change adds the one share policy that stock now needs, since
the NHE5 binding and this assembly both draw on it. No component here
touches NHE5, ARF6 or the ion pools. Both subunits move into and out of
the pair and are never consumed, so the complex holds material rather
than destroying it; SCAMP1 lost to turnover is lost from the free pool
only, as l01_nhe5 treats its own free carrier.

Rates and amounts. Borrowed: the SkaPairing capture and escape scales
this cell already uses for one-to-one reversible pairing, the same ones
l11_esyt2 borrows for its tether, so the assembly is on the house scale
rather than a measured affinity, which PMID 9224770 does not report; and
l01_nhe5's 0.1/T free-carrier loss for free SCAMP1, with a matching
supply that holds the declared 0.5 U pool. Assumed: the 0.5 U free
SCAMP1 cohort, illustrative and chosen to be comparable to whatever
SCAMP2 pulse l01_nhe5 is given, which its near-equimolar measured
abundance makes reasonable. Like the SCAMP2 cohort it is zero-supplied
by default in the sense that nothing happens until l01_nhe5's optional
NHE5 and adaptor pulses are supplied, so the competition is conditional
on that scenario and silent otherwise.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_nhe5 import adaptor as scamp2
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScampPairing(SkaPairing):
    source = (
        "CORUM-1695 with PMID 9224770: SCAMP1 O15126 and SCAMP2 O15127 "
        "form a complex annotated to post-Golgi vesicle-mediated "
        "transport (GO:0006892). Measured: that the two associate. "
        "Unresolved in CORUM: the active stoichiometry, so one SCAMP1 per "
        "SCAMP2 is assumed, supported by their near-equimolar hepatocyte "
        "abundance (PMID 35579278 EV2 Tab3 rows 2195 and 2196). No "
        "affinity or rate is reported, so the borrowed one-to-one capture "
        "and escape scales of this cell's SkaPairing stand in for them. "
        "Both subunits are retained in the pair and released on escape; "
        "the SCAMP2 held here is the same pool l01_nhe5 spends as the "
        "NHE5 adaptor, which is the point of the change."
    )


scamp1 = cell.stock(cytosol, "available_scamp1", U)
complexed = cell.stock(cytosol, "scamp1_scamp2", U)
parts: tuple[Component, ...] = (
    ScampPairing(first=scamp1, second=scamp2, pair=complexed).named(
        "l11b_scamp1_scamp2_assembly"),
    # Two draws on free SCAMP1, the pairing above and the loss below, so its
    # policy belongs here with the stock.
    Access(pool=scamp1).named("available_scamp1_access"),
    # Two draws on the pair as well, its own escape above and the ternary
    # addition in l11b_scamp_ternary, which builds on this complex rather than
    # pairing the free subunits a second time.
    Access(pool=complexed).named("scamp1_scamp2_access"),
    synthesis(scamp1, 0.05 * U / T, source="Effective supply holding the declared 0.5 U free "
              "SCAMP1 pool at the loss below. Assumed; the measured 2.43e+05 copies/cell "
              "(PMID 35579278 EV2 Tab3 row 2195) is whole-cell and does not set U."),
    degradation(scamp1, 0.1 / T, source="Borrow l01_nhe5's 10 T free-carrier lifetime so both "
                "free SCAMP pools are on one scale. Assumed, not measured."),
)
start: dict[Stock, Quantity] = {scamp1: 0.5 * U, complexed: 0 * U}
