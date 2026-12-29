"""AQP1 gives CO2 a second passive route across the plasma membrane.

R-HSA-1247649 "AQP1 tetramer transports CO2 from cytosol to extracellular
region" (human release 99, Erythrocytes take up oxygen and release carbon
dioxide). l08_aqp1 builds the surface AQP1 cohort for the water pathway
only and says so; l08b_rhag_co2 connected the cell's two CO2 pools through
RHAG and states in as many words that AQP1, the larger red cell CO2 route in
the same papers, has no gas path and that adding it belongs with AQP1. This
is that leg, built as a separate module on l08_aqp1's cohort exactly as the
RHAG gas route is built on l08_rhag's.

Evidence by kind. Measured: PMID 9486145 (Nakhoul et al. 1998, Am J Physiol)
expressed AQP1 in Xenopus oocytes and found the CO2-induced surface pH
transient enlarged, the first direct evidence that AQP1 raises membrane CO2
permeability; PMID 17012249 (Endeward et al. 2006, FASEB J) concluded from
human red cell measurements that AQP1 is a major pathway, carrying the
greater part of that membrane's CO2 permeability; PMID 16563834 (Endeward
et al. 2006) measured red cell CO2 permeability across blood-group
deficiencies, the companion result l08b_rhag_co2 already cites; PMID
19273840 (Musa-Aziz et al. 2009, PNAS) found AQP1 the more CO2-selective and
RhAG the more NH3-selective of the two. PMID 12754312 is among the event's
references and is not characterised here.

Borrowed: the form. The two symmetric passage flows repeat the dilute,
gradient-driven pair of l08b_rhag_co2, which has no protonated or trapped
state to carry over for a gas. The channel cohort, its surface supply and
its loss stay in l08_aqp1, so changing AQP1 abundance there moves water and
this gas route together.

Assumed, replaceable: 0.6/(U T) per channel U, twice the RHAG CO2 value of
l08b_rhag_co2, so AQP1 is the larger route at matched channel amounts. Only
the direction of that inequality is measured (Endeward 2006 for the red cell
share, Musa-Aziz 2009 for relative CO2 selectivity); neither result was
converted to a per-U permeability here, and the cell sets AQP1 and RHAG
abundances by scenario rather than to red cell copy numbers, so the factor
of two is a stand-in for a route-level ratio and not a per-site claim.
Equal effective volumes on the two sides, as in l08_rhag and l08b_rhag_co2,
so equal amounts give no net flux and the standing amounts set the direction.

Units of the cohort. The record names the tetramer; l08_aqp1 counts water
pores at four per tetramer, so tetramer equivalents are that stock divided
by four. The permeability above is defined per pore equivalent on the stock
as it stands, which absorbs the unresolved question of whether CO2 uses the
four monomeric pores or the central pore. A resolved site would rescale the
parameter, not change the flows.

What changes and who sees it. Cytosolic CO2 falls and extracellular CO2
rises whenever the inside is the fuller side, and the reverse otherwise, on
the same two pools l08b_rhag_co2 joined: the cytosolic gas l03_bbox1
declares, which BBOX1 decarboxylation and the hydroxylases feed and CA1
(l06_ca1) and the optional CA3 cohort (l01_ca3) hydrate, and the
extracellular gas l11_ca4 declares, which CA IV and the CA XIV cohort of
l08_ae3 hydrate to the extracellular bicarbonate of l02_slc4a7 that AE3
exchanges for chloride. With AQP1 supplied, the carbonic anhydrase faces now
equilibrate through two routes rather than one, and RHAG's amine block in
l08b_rhag_co2 no longer closes gas movement completely: that contrast,
AQP1's insensitivity to NH4Cl, is the one that paper names, and it becomes
visible here. The gas leaving the cytosol goes under the one allocation
policy that pool already has, the proportional 2/T share placed on it by the
Hydration component of l11_aqp6; no second policy is added here, and the
extracellular pool keeps whatever policy its owner l11_ca4 gives it.

Left out rather than set to zero: the DIDS sensitivity Endeward et al. used
to separate the AQP1 route, since the cell has no DIDS pool; any unstirred
layer; hydration inside the pore; and the cGMP-gated central cation mode
l08_aqp1 already excludes. Implemented, not exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_bbox1 import gas as inside
from runs.contributions.l08_aqp1 import channels
from runs.contributions.l11_ca4 import gas as outside


class AquaporinGasPassage(Component):
    source = (
        "R-HSA-1247649, passive transport down the gradient. PMID 9486145 "
        "for AQP1-dependent CO2 permeability in oocytes and PMID 17012249 "
        "for AQP1 as a major red cell CO2 pathway; PMID 19273840 for its "
        "relatively higher CO2 than NH3 selectivity against RhAG. Repeat "
        "the symmetric dilute form of l08b_rhag_co2 at 0.6/(U T) per "
        "channel U, twice its RhAG CO2 permeability. Measured in direction "
        "only; the factor is assumed and replaceable. No amine block: "
        "PMID 17712059 reports the Rh-independent pathway is not "
        "inhibitable by NH4Cl, so this route carries no blocker term. "
        "Equal effective volumes, no counter-ion, no charge, no hydration "
        "in the pore. The channel is read and retained."
    )
    channel: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    permeability = parameter(0.6 / (U * T), nonnegative=True)
    entry = flow(source=bath, target=free, rate=permeability * channel * bath,
                 publish_total=True)
    exit_cell = flow(source=free, target=bath, rate=permeability * channel * free,
                     publish_total=True)


route = AquaporinGasPassage(channel=channels, bath=outside, free=inside).named(
    "l08b_aqp1_co2_passage"
)
# No stock is declared here: the channel cohort belongs to l08_aqp1 and both
# gas pools to l03_bbox1 and l11_ca4, with their starting amounts and single
# allocation policies in those files. With no AQP1 supplied, which is
# l08_aqp1's default, this route carries nothing.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
