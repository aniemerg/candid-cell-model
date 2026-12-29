"""R-HSA-1237038. Band 3 finally moves anions, not just sits on ankyrin.

SLC4A1 is in the cell twice as a protein and never as a transporter.
l12_ank1 declares the untethered band 3 cohort and the cohort held on
ankyrin at the spectrin skeleton, and l01_epb42 and the Rh files name it
as a partner, but nothing exchanged an anion. This file gives that
protein its reaction: cytosolic bicarbonate out for extracellular
chloride in, down the two gradients, which is the chloride shift that
completes the erythrocyte carbon route.

The route it closes. l08b_rhag_co2 brings extracellular CO2 in on RHAG,
CA2 in l11_aqp6 hydrates it to cytosolic bicarbonate, and band 3 now
sends that bicarbonate out and brings chloride in. Without this step the
cytosolic bicarbonate had only the carbonic anhydrases and the other
exchangers to go to and the gas route ended in the cytosol.

Evidence by kind. Measured: PMID 8972395 (Knauf et al. 1996, J Gen
Physiol) measured chloride transport in human red cell membranes at 38
degrees and found it asymmetric; PMID 11606574 (Sterling et al. 2001,
JBC) showed the functional interaction of carbonic anhydrase II with
chloride/bicarbonate exchangers, the transport metabolon, so CA2 raises
bicarbonate transport; PMID 12933803 (Sterling et al. 2003, JBC) found
an AE1 mutant with deficient bicarbonate but normal chloride transport
that CA2 on an adjacent protomer rescued, which places the facilitation
on the bicarbonate limb and shows it acting across the dimer. Borrowed:
the kinetic form and all of its constants. The AeThree component of
l08_ae3 is instantiated unchanged, so this exchange keeps its symmetric
1/T turnover, its 1 U affinity scales on all four pools and its 1.2
facilitation gain with a 1 U half point, that gain having been measured
for AE3 with CA XIV rather than for AE1 with CA2; PMID 11606574 and
PMID 12933803 support a facilitation for this pair without a figure
converted here. Assumed, and a clear simplification: the form is
symmetric in both directions, while PMID 8972395 measured chloride
transport to be asymmetric in exactly this membrane, so the asymmetry is
understated and this is the first thing to replace. The gain is applied
to both limbs as in l08_ae3, where PMID 12933803 puts it on the
bicarbonate limb only.

Both cohorts conduct. The ankyrin tether of l12_ank1 restricts where
band 3 sits, not whether it transports, so the untethered and the
tethered pools each get their own exchange and their capacities add
rather than one excluding the other. Nothing here consumes or moves
band 3, so l12_ank1 keeps the whole receptor balance, its anchoring and
its release, and tethering more of it does not reduce transport in this
form. That is a statement worth testing rather than an established one:
no measurement of a transport difference between the two cohorts is
used, and one exchange instance can be set to zero turnover to separate
them.

What changes and who sees it. Cytosolic bicarbonate and extracellular
chloride fall while extracellular bicarbonate and cytosolic chloride
rise, one for one in both pairs, and the exchange reverses when the
gradients do. The chloride pools are the ones l06_slc6a14 declares and
allocates, so the SLC6A14 uptake, the KCC2 export and the other
exchangers see the chloride arriving. The extracellular bicarbonate is
the pool l02_slc4a7 declares, which NBCn1 carries back in and CA IV in
l11_ca4 and the CA XIV cohort of l08_ae3 keep in step with
extracellular CO2. The cytosolic bicarbonate had many draws and no
allocation policy at all; its one policy is added at its declaration in
l11_aqp6 rather than here.

The CA2 dependence, now measured for this pair (R-HSA-1247665, whose
references are these). PMID 11606574, "A transport metabolon": the AE1
cytoplasmic C-terminal domain carries a CAII binding site, and in
transfected human HEK293 cells AE1-mediated Cl-/HCO3- exchange fell
50-60% under acetazolamide, fell 61 +/- 4% when wild-type CAII was
displaced by the catalytically dead V143Y mutant, and reached only 10%
of wild-type in AE1 mutants unable to bind CAII at all. PMID 12933803
adds that CA2 co-expression raises wild-type Cl-/HCO3- exchange but not
Cl-/Cl- exchange, and that tail mutants which cannot bind CA2 are
inactive as Cl-/HCO3- exchangers while exchanging Cl- for Cl- normally:
the requirement is on the bicarbonate limb, read as channelling of
HCO3- to AE1's intracellular site. Both cycles of AeThree are
Cl-/HCO3-, so the factor applies to both as it stands. The gain is set
from the binding mutants, the widest of the three spans, because this
form has one CA2 input standing for active CA2 at the site; the
narrower acetazolamide and V143Y spans are what remains when the
complex is intact but the enzyme is dead, which is not a separate state
here. Assumed with it: that endogenous CA2 in those wild-type cells was
saturating for the interaction, so the tenfold belongs at the
saturating limit, which the inherited 1 U half response reaches within
a few U. CA2 is read, not consumed, so the enzyme is not diverted from
bulk hydration -- the metabolon is not resolved as a bound complex
here, and would need a rate form AeThree does not have. CA2 abundance
is therefore now load-bearing for this transport, and its zinc loading
is resolved in l08_ca_zinc.

Not included. The protomer-level detail of PMID 12933803, the DIDS
sensitivity of band 3, its glycolytic-enzyme and deoxyhaemoglobin
binding at the cytosolic domain, and any pH dependence beyond the
buffered protons these files already assume. No erythroid state is
imposed: the cohorts are whatever l12_ank1 is given, and both start
empty there, so by default this file moves nothing.

Compare cytosolic and extracellular bicarbonate, both chloride pools and
cytosolic CO2 at matched CA2 as the band 3 cohorts vary, including with
all of it tethered, and with the RHAG gas route open and closed. Count
one chloride per bicarbonate in each direction and the carbon across
both gas and both bicarbonate pools. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_slc4a7 import outside as bicarbonate_out
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_ae3 import AeThree
from runs.contributions.l11_aqp6 import bicarbonate, enzyme as ca2
from runs.contributions.l12_ank1 import anchored, mobile


class BandThreeExchange(AeThree):
    source = (
        "R-HSA-1237038 and R-HSA-1247665, exchange down the two "
        "gradients in either direction. Keep the l08_ae3 form and its "
        "1 U affinity scales, which understate the chloride asymmetry "
        "PMID 8972395 measured in this membrane (K1/2o 3.8 mM external "
        "Cl-, K1/2s 106 mM with both sides varied, unloaded-site "
        "asymmetry 0.046 to 0.107): changing them would mean changing "
        "AeThree, which AE3 shares. Replace only the gain, which was "
        "borrowed from AE3 with CA XIV, by the value measured for this "
        "pair: AE1 mutants that cannot bind CAII keep 10% of wild-type "
        "Cl-/HCO3- exchange in human HEK293 cells (PMID 11606574), so "
        "the saturating factor is tenfold and the gain is 9. One "
        "chloride per bicarbonate, protons and water buffered, carrier "
        "retained."
    )


parts: tuple[Component, ...] = (
    BandThreeExchange(carrier=mobile, enzyme=ca2, ci=chloride_in, co=chloride_out,
                      bi=bicarbonate, bo=bicarbonate_out,
                      gain=9).named("l08b_slc4a1_mobile_exchange"),
    BandThreeExchange(carrier=anchored, enzyme=ca2, ci=chloride_in, co=chloride_out,
                      bi=bicarbonate, bo=bicarbonate_out,
                      gain=9).named("l08b_slc4a1_tethered_exchange"),
)
# No new stock: the two band 3 cohorts, CA2, both chloride pools and both
# bicarbonate pools are declared elsewhere, so nothing starts here.
start: dict[Stock, Quantity] = {}
