"""R-HSA-1237069. RHAG also conducts CO2, joining the two CO2 pools.

l08_rhag builds the channel and its surface cohort for the neutral amine
only, and says in as many words that it models CH3NH2 passage without
excluding other substrates. The record here is the other substrate:
CO2 crossing the plasma membrane on the same protein, passively and down
its gradient. The cell already holds both ends and never connected them.
Extracellular CO2 is the pool l11_ca4 declares for GPI-anchored CA IV,
and cytosolic CO2 is the pool l03_bbox1 declares, which the BBOX1
decarboxylation and many hydroxylases feed and CA1 and CA3 hydrate. Until
now a carbon could appear on either side and never cross.

Evidence by kind. Measured: PMID 17712059 (Endeward et al. 2008, FASEB J)
identified RhAG as a CO2 channel in the human red cell membrane, which is
human protein in its own cell; PMID 16563834 (Endeward et al. 2006)
measured red cell membrane CO2 permeability in blood deficient in
various blood groups; PMID 19273840 (Musa-Aziz et al. 2009, PNAS)
compared CO2 and NH3 selectivities of AQP1, AQP4, AQP5, AmtB and RhAG
and found RhAG relatively the more NH3-selective and AQP1 the more
CO2-selective. Borrowed: the form and the channel. The two symmetric
passage flows repeat those of the Methylamine component of l08_rhag,
which cannot simply be instantiated for a gas because its other two
cycles trap a protonated form that CO2 does not have. The channel stock,
its surface supply and its loss stay in l08_rhag, so changing RHAG there
changes amine entry and this gas route together. Assumed: the
permeability per channel U, set at 0.3/(U T), a little under a third of
the amine value in l08_rhag. The direction of that inequality is the
Musa-Aziz result; the factor is not taken from their surface-pH
measurements, which are not converted to a per-U permeability here, and
it is replaceable. Also assumed, as in l08_rhag, equal effective volumes
on the two sides, so equal amounts give no net flux and the standing
amounts alone set the direction.

What changes and who sees it. The extracellular CO2 pool falls while
the cytosolic one rises whenever the outside is the fuller side, and the
reverse when a decarboxylation has loaded the inside, which is the
passive behaviour the record describes. Two carbonic anhydrase sets then
see it from opposite faces: outside, CA IV in l11_ca4 and the CA XIV
cohort of l08_ae3 hydrate CO2 to the extracellular bicarbonate pool of
l02_slc4a7, which AE3 exchanges for chloride and NBCn1 carries in;
inside, CA1 in l06_ca1 and the optional CA3 cohort of l01_ca3 hydrate it
to the cytosolic bicarbonate pool of l11_aqp6, from which YRDC draws.
So RHAG now couples the chloride and bicarbonate exchangers on one side
to the cytosolic carbamoyl donor on the other, through one gas. The gas
passage out of the cytosol goes under the one allocation policy that
pool already has, the proportional 2/T share placed on it by the
Hydration component of l11_aqp6; no second policy is added.

The amine blocks the gas, measured. PMID 17712059 did not only identify
the pathway, it separated it pharmacologically: the Rh CO2 pathway is
inhibitable at extracellular pH 7.4 by NH4Cl with an I50 of about 10 mM,
corresponding to an I50 for NH3 of about 0.3 mM, while the Rh-independent
pathway -- presumably AQP1 -- is not inhibitable by NH4Cl/NH3 at all. So
the channel's two substrates compete for it, which is what makes the
selectivity ratio of PMID 19273840 a property of one pore rather than of
two routes. That competition is now in the rate: both passage flows are
scaled by 0.3 U/(0.3 U + amine), reading the neutral amine pool l08_rhag
already carries. Measured: the 0.3 mM I50, converted at the 1 mM/U scale
these modules use, and that the block is on this route and not the
aquaporin one. Borrowed: the inhibitor. The measurement used NH3 and the
cell's pool is the neutral methylamine l08_rhag chose as its analogue, so
the same I50 is applied to it; a methylamine I50 is not reported.
Assumed: that a single hyperbolic block describes it, that it is
symmetric in the two directions as a pore block should be, and that the
amine's own passage is unaffected -- l08_rhag keeps that rate, so the
coupling runs one way only here. With no amine supplied, which is the
default, the factor is one and nothing changes; an amine pulse now costs
CO2 permeation, which both carbonic anhydrase faces then see.

Not included. AQP1, which the same two papers make the larger CO2 route
in red cells, is in l08_aqp1 without a gas path; adding it belongs with
that file, not here, so the absolute red cell permeability is understated
rather than attributed wholly to RHAG. Its insensitivity to NH4Cl is the
contrast that would make the block informative once it has a gas path.
The Rh complex partners RHCE and RHD, the DIDS sensitivity of
PMID 16563834, any unstirred layer, and hydration inside the channel are
left out. An erythroid context is not imposed: RHAG abundance is whatever
l08_rhag supplies.

Compare extracellular and cytosolic CO2, both bicarbonate pools and
chloride at matched CA1 as surface RHAG varies, including zero, and with
a loaded outside pool against a loaded inside one. Count the carbon
across both gas pools, both bicarbonate pools and the decarboxylation
inputs. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_bbox1 import gas as inside
from runs.contributions.l08_rhag import free as amine, rhag
from runs.contributions.l11_ca4 import gas as outside


class CarbonDioxidePassage(Component):
    source = (
        "R-HSA-1237069, passive transport down the gradient. PMID "
        "17712059 for RhAG as a CO2 channel in the human red cell and "
        "PMID 19273840 for its relatively lower CO2 than NH3 "
        "selectivity. Repeat the symmetric dilute form of the l08_rhag "
        "amine passage at 0.3/(U T) per channel U, a little under a "
        "third of its amine permeability; the inequality is measured in "
        "direction only and the factor is assumed. Equal effective "
        "volumes, no counter-ion, no charge and no hydration in the "
        "pore. The channel is read and retained. PMID 17712059 also "
        "measured the block: the Rh CO2 pathway has an I50 of about "
        "10 mM NH4Cl at pH 7.4, an NH3 I50 of about 0.3 mM, while the "
        "Rh-independent pathway is not inhibitable. Apply 0.3 U as a "
        "hyperbolic block by the neutral amine of l08_rhag, which "
        "stands in for NH3 there, symmetric in both directions. The "
        "amine is read, not consumed, and its own passage is unchanged."
    )
    channel: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    blocker: Stock = reads_amount(U)
    permeability = parameter(0.3 / (U * T), nonnegative=True)
    block_half = parameter(0.3 * U, within=(0.001, 1000))
    _open = block_half / (block_half + blocker)
    entry = flow(source=bath, target=free, rate=permeability * channel * bath * _open,
                 publish_total=True)
    exit_cell = flow(source=free, target=bath, rate=permeability * channel * free * _open,
                     publish_total=True)


# No new stock: both CO2 pools and the channel are declared elsewhere, so
# this file declares nothing and sets no starting amount.
parts: tuple[Component, ...] = (
    CarbonDioxidePassage(channel=rhag, bath=outside, free=inside,
                         blocker=amine).named("l08b_rhag_co2_passage"),
)
start: dict[Stock, Quantity] = {}
