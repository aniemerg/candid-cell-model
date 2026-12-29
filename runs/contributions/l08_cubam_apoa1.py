"""Filtered apoA-I occupies the same cubam receptor as intrinsic
factor-B12 (R-HSA-264848, Reactome human release 99, "apoA-I binds to
CUBN:AMN").

The limiting free partner is the receptor itself. l06_cubam already
builds the apical CUBN:AMN cohort, its DAB2-dependent pit entry and its
return, with intrinsic factor-B12 as the single cargo and a closed
0.25 U receptor cohort. apoA-I is a second ligand for the same site, so
every complex formed here is one receptor not available for IF-B12, and
one DAB2 pit equivalent taken from the budget l12_prl and the rest of
the clathrin cargo share. The competing reaction that sees it is
therefore IF-B12 uptake in that same module, and pit occupancy
throughout.

Measured. Kozyraki et al. 1999, Nat Med, PMID 10371504 (this event's
reference): apoA-I was isolated by cubilin affinity chromatography,
surface plasmon resonance showed high-affinity binding of both apoA-I
and HDL to cubilin, cubilin-expressing yolk sac cells endocytosed
125I-HDL in a way blocked by antibodies against either apoA-I or
cubilin, and known functional cubilin deficiencies lose apoA-I in the
urine. Kan et al. 2007, J Lipid Res, PMID 17652309 (the event's other
reference), makes the competition explicit: apoA-II is reabsorbed in
the first segment of the kidney proximal tubule, colocalises with
cubilin and megalin at the brush border, is targeted to lysosomes, and
effectively competes with apoA-I for uptake, inhibitable by
anti-cubilin antibodies; kidney cortical cells expressing megalin alone
internalise LDL but not apoA-II, so the shared site is cubilin's.
That paper also establishes the dependence used here as the
conditional: renal catabolism of apoA-II scales with its plasma
concentration across transgenic lines, which a first-order dependence
on filtrate ligand reproduces without any further switch.

Neither abstract gives a dissociation constant for apoA-I on cubilin
beyond "high affinity", and no rate constant exists for the uptake. So
the binding, recruitment, entry and return coefficients are the
l06_cubam values reused unchanged, by instantiating its own CubamEntry
component rather than writing a second one: same receptor, same
adaptor, same pit kinetics, same 0.4/T return. What that borrow
absorbs is any difference in affinity or in internalisation rate
between a lipid-poor apolipoprotein and intrinsic factor-B12 -- equal
coefficients are an assumption, and the direction the evidence gives
(high affinity for both) does not rank them.

What changes over time, and the opposing changes. Receptor leaves the
apical pool as the filtrate ligand binds, returns through its own pit,
endosome and recycling transit, and the ligand is delivered inside.
Filtrate apoA-I and free apical receptor fall together while the
docked, pit-held and delivered pools rise; the receptor comes back, the
ligand does not.

What happens to the cargo. PMID 17652309 finds the reabsorbed
apolipoprotein in lysosomes, so the delivered pool is given a
first-order loss standing for lysosomal proteolysis, at the 0.1/T the
cell uses for a 10 T residence elsewhere. That rate is assumed; no
degradation rate is reported. It is a loss, not a transfer to an amino
acid pool, because no such accounting exists here for a whole
apolipoprotein -- the protein leaves this balance when it is digested,
and that is stated rather than hidden.

Compartment note. The filtrate pool is named and kept separate as
l08_octn2 does for proximal filtrate carnitine: the apoA-I that
l04_apoa1_ppara makes and l08_nascent_hdl lipidates belongs to the
secreting cell, and the one reabsorbed here arrives from the
glomerular filtrate. Joining them would assert that this cell both
secretes and refilters its own apoA-I, which the evidence does not
support; they are left as distinct pools, which is an explicit
modelling choice, not an oversight.

Conditional on input: the filtrate pool starts empty with no supply, so
the route is silent in the reference cell and is exercised by a pulse,
exactly as the IF-B12 cargo already is in l06_cubam. The hepatocyte
total of 4.62e4 AMN copies per cell (PMID 35579278, EV2 Tab3 row 8738)
is of record and sets no amount here: it is a whole-cell gene-level
count, in the wrong tissue for an apical brush border, and l06_cubam's
receptor cohort keeps its own 0.25 U.

Ownership: l06_cubam keeps the receptor cohort, its component and its
return; l11_dab2 keeps the pit; this module owns the filtrate and
endosomal apoA-I pools and the transit pools of this second route.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cubam import CubamEntry, surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ApoA1Uptake(CubamEntry):
    source = (
        "PMID 10371504: cubilin is a high-affinity apoA-I and HDL "
        "receptor by surface plasmon resonance, and cubilin-expressing "
        "cells endocytose HDL in an apoA-I- and cubilin-dependent way; "
        "PMID 17652309: the apolipoprotein is reabsorbed in the "
        "proximal tubule, competes with apoA-I for cubilin and reaches "
        "lysosomes. No constant is reported for either, so every "
        "coefficient is l06_cubam's, unchanged, including the shared "
        "DAB2 pit recruitment. Equal affinity and equal "
        "internalisation to IF-B12 are assumed."
    )


filtrate, docked, loaded, internal, delivered = pools = tuple(
    cell.stock(cytosol, name, U) for name in (
        "proximal_filtrate_apoa1", "cubam_apoa1", "pit_cubam_apoa1",
        "recycling_cubam_apoa1", "endosomal_apoa1",
    )
)
parts: tuple[Component, ...] = (
    ApoA1Uptake(exposed=surface, cargo=filtrate, docked=docked, adaptor=pit,
                loaded=loaded, internal=internal,
                delivered=delivered).named("l08_cubam_apoa1_uptake"),
    Access(pool=filtrate).named("l08_proximal_filtrate_apoa1_access"),
    Access(pool=delivered).named("l08_endosomal_apoa1_access"),
    degradation(delivered, 0.1 / T,
                source="PMID 17652309 finds the reabsorbed apolipoprotein in "
                       "lysosomes; the 10 T residence is assumed and no digestion "
                       "rate is reported. The protein leaves this balance here."),
)
# Illustrative: pulse filtrate apoA-I against a standing IF-B12 pulse and
# compare endosomal B12 delivery, free apical receptor and DAB2 pit
# occupancy with and without it, and at two filtrate concentrations for
# the plasma-concentration dependence PMID 17652309 measured. Count each
# receptor once across apical, both docked forms, both pit forms and both
# recycling pools, and each apoA-I once across filtrate, receptor-bound,
# delivered and digested.
start: dict[Stock, Quantity] = {s: 0 * U for s in pools}
