"""R-HSA-2395879. NUDT18 on 8-oxo-dGDP, the substrate its measurement
was made on, with a source and the same branch point.

The third diphosphate of this enzyme here, and the one whose constant is
measured rather than borrowed. Assembled from components already in the
cell: the guanine oxidation subclass of l05b_oxo_dgtp_source, the
diphosphatase and the kinase return of l05b_nudt18_oxo_gdp. Nothing new
but the wiring, the measured Km and this note.

Measured. Takagi et al. 2012, J Biol Chem, PMID 22556419, PMC3375575,
recombinant human MTH3, Table 1: Km about 10.7 micromolar for
8-oxo-dGDP, the lowest of the diphosphates they report, mapped at the 10
micromolar per U scale l03_nudt18 states, so 1.07 U. The same table's
11.7 micromolar for 8-oxo-GDP is used in l05b_nudt18_oxo_gdp, and the
two near-equal efficiencies are the paper's point: this enzyme does not
distinguish the ribose from the deoxyribose, while MTH1 and MTH2 handle
the triphosphates. The turnover anchor remains the assumption set out in
l05b_nudt18_oxo_gdp, since that paper's Vmax per milligram cannot be
compared with the kcat l03_nudt18 anchors its prenyl branch on.

Where the lesion comes from and where it can go. It is made from the
shared cytosolic dGDP pool l10_pyruvate owns, at the assumed fivefold
guanine rate of l05b_oxo_dgtp_source, spending one cytosolic peroxide
equivalent against PRDX1 reduction in l05_catalase, so it is silent
without an oxidative input and it competes for dGDP with the kinase
traffic in l10_ndpk_dg and l10_pyruvate itself. Then the same two fates:
this enzyme returns one phosphate to the cytosolic pool l10_nak owns and
leaves the monophosphate, or the nucleoside diphosphate kinase spends one
ATP and raises the lesion to 8-oxo-dGTP, which lands in the pool
l11_nudt1 owns, where its deoxy branch cuts it at the family's reference
turnover and what escapes reaches a primer through
l05b_oxo_dgtp_source. That closes the guanine loop the same way the
adenine one closed in l05b_nudt18_oxo_dadp: the diphosphate sanitation
decides how much the triphosphate sanitation has to catch.

Boundaries. The monophosphate is a terminal tally, counted apart from
the 8-oxo-dGMP the triphosphate route in l11_nudt1 leaves, so the two
entry points stay separable. The prenyl competition is carried over at
the measured prenyl constants and is still one-sided. Magnesium and
water buffered.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_dolichol import fpp
from runs.contributions.l02_glycan import kinase
from runs.contributions.l03_nudt18 import active as nudt18
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l05_ggtase import ggpp
from runs.contributions.l05b_nudt18_oxo_gdp import OxoGuanylateDiphosphatase, OxoGuanylateRecharge
from runs.contributions.l05b_oxo_dgtp_source import PurineNucleotideOxidation
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_pyruvate import dgdp
from runs.contributions.l11_nudt1 import deoxy as oxo_dgtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OxoDeoxyguanylateDiphosphatase(OxoGuanylateDiphosphatase):
    source = (
        "The same reaction, enzyme pool, prenyl competition and 1/T "
        "anchor as in l05b_nudt18_oxo_gdp, on the substrate R-HSA-2395879 "
        "names. Measured for this one: Km 10.7 micromolar in Table 1 of "
        "PMID 22556419, so 1.07 U at 10 micromolar per U. The enzyme is "
        "read and retained, so no enzyme-substrate complex is counted, "
        "and one monophosphate and one phosphate leave per turnover."
    )


# Declared and owned here: this lesion and its monophosphate. dGDP keeps
# its owner (l10_pyruvate) with its shared draw, the peroxide
# l05_catalase, the enzyme l03_nudt18 with its one supply and loss, the
# prenyl substrates l02_dolichol and l05_ggtase, the NDPK cohort
# l02_glycan, the adenylates l10_exchange, the phosphate l10_nak and the
# 8-oxo-dGTP pool l11_nudt1, which this only adds to and which already
# carries its policy there. Two components here draw on the lesion, so it
# carries one policy.
damaged, monophosphate = states = tuple(cell.stock(cytosol, name, U) for name in (
    "oxo_dgdp", "oxo_dgmp_from_diphosphate",
))
parts: tuple[Component, ...] = (
    PurineNucleotideOxidation(
        nucleotide=dgdp, oxidant=peroxide, damaged=damaged, encounter=0.05 / (U * T),
    ).named("l05b_dgdp_eight_hydroxylation"),
    OxoDeoxyguanylateDiphosphatase(
        enzyme=nudt18, substrate=damaged, prenyl_short=fpp, prenyl_long=ggpp,
        monophosphate=monophosphate, pi=phosphate_c, half=1.07 * U,
    ).named("l05b_nudt18_oxo_dgdp_hydrolysis"),
    OxoGuanylateRecharge(
        mobile=kinase, donor=atp_c, spent=adp_c, acceptor=damaged, product=oxo_dgtp,
    ).named("l05b_ndpk_oxo_dgdp_recharge"),
    Access(pool=damaged).named("l05b_oxo_dgdp_access"),
)
# Compare NUDT18 raised or lowered with the peroxide pool loaded at
# matched dGDP and NDPK: either the lesion leaves at the diphosphate, or
# one ATP sends it up to the triphosphate for NUDT1 to catch, with what
# neither catches ending in a primer. Illustrative: the lesion rate, the
# turnover anchor and the kinase's indifference to the lesion are assumed.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
