"""R-HSA-2395965. NUDT18 on 8-oxo-dADP, with the same branch point as
the guanine diphosphate and a source for the lesion.

Built entirely from components already here: the oxidation step of
l05b_nudt1_oxo_atp, the diphosphatase of l05b_nudt18_oxo_gdp and the
kinase return of l10_ndpk_dt, rewired for the deoxyadenylate. Only the
constants and one subclass note are new.

Evidence. R-HSA-2395965 assigns this reaction to the same work as the
guanine diphosphate, Takagi et al. 2012, J Biol Chem, PMID 22556419,
PMC3375575, recombinant human MTH3, which measured Km 10.7 and 11.7
micromolar for 8-oxo-dGDP and 8-oxo-GDP and showed the enzyme is
specific for diphosphates rather than the triphosphate MTH1 handles. No
constant for the adenine diphosphate was available here, so the 1.1 U
used below is borrowed from those guanine rows at the 10 micromolar per
U scale l03_nudt18 states, not measured for this substrate. The 1/T
turnover anchor is the assumption explained in l05b_nudt18_oxo_gdp.

Where the lesion comes from and where it can go. It is made from the
cytosolic dADP pool l05_txnrd1 owns and one peroxide equivalent from
l05_catalase, at the same assumed effective rate as the other adenine
lesions, so it is silent without an oxidative input and competes with
PRDX1 reduction for that peroxide. From there the same two fates as the
guanine diphosphate: this enzyme takes it to the monophosphate and
returns one phosphate to the cytosolic pool l10_nak owns, or the
nucleoside diphosphate kinase spends one ATP to raise it to 8-oxo-dATP,
which lands in the pool l05b_nudt1_oxo8_datp owns, where NUDT1 clears it
at its measured constants and what escapes reaches a primer through
l06_primosome. So the sanitation of the diphosphate decides how much
work the triphosphate sanitation has to do, and raising NUDT18 is what
keeps the lesion out of that loop.

Boundaries. The monophosphate is a terminal tally, as every oxidized
monophosphate in these modules is. The competition with the prenyl
diphosphates in l03_nudt18 is carried over from the guanine module at
their measured constants and is still one-sided: that module's prenyl
branches do not see the nucleotide substrates. Magnesium and water
buffered.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dolichol import fpp
from runs.contributions.l02_glycan import kinase
from runs.contributions.l03_nudt18 import active as nudt18
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l05_ggtase import ggpp
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l05b_nudt1_oxo8_datp import damaged as oxo8_datp
from runs.contributions.l05b_nudt1_oxo_atp import AdenylateOxidation
from runs.contributions.l05b_nudt18_oxo_gdp import OxoGuanylateDiphosphatase, OxoGuanylateRecharge
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OxoDeoxyadenylateDiphosphatase(OxoGuanylateDiphosphatase):
    source = (
        "The same reaction and the same enzyme pool as in "
        "l05b_nudt18_oxo_gdp, on the adenine diphosphate that "
        "R-HSA-2395965 names, with the prenyl competition and the 1/T "
        "anchor unchanged. Borrowed, not measured for this substrate: a "
        "1.1 U half-saturation, from the 10.7 and 11.7 micromolar Km of "
        "the two guanine diphosphates in Table 1 of PMID 22556419 at 10 "
        "micromolar per U. The enzyme is read and retained, so no "
        "enzyme-substrate complex is counted, and one monophosphate and "
        "one phosphate leave per turnover."
    )


# Declared and owned here: this lesion and its monophosphate. dADP keeps
# its owner (l05_txnrd1) with its existing access, the peroxide
# l05_catalase, the enzyme l03_nudt18 with its one supply and loss, the
# prenyl substrates l02_dolichol and l05_ggtase, the NDPK cohort
# l02_glycan, the adenylates l10_exchange, the phosphate l10_nak and the
# 8-oxo-dATP pool l05b_nudt1_oxo8_datp, which this only adds to. Two
# components here draw on the lesion, so it carries one policy.
damaged, monophosphate = states = tuple(cell.stock(cytosol, name, U) for name in (
    "oxo8_dadp", "oxo8_damp_from_diphosphate",
))
parts: tuple[Component, ...] = (
    AdenylateOxidation(nucleotide=dadp, oxidant=peroxide, damaged=damaged,
                       ).named("l05b_dadp_eight_hydroxylation"),
    OxoDeoxyadenylateDiphosphatase(
        enzyme=nudt18, substrate=damaged, prenyl_short=fpp, prenyl_long=ggpp,
        monophosphate=monophosphate, pi=phosphate_c, half=1.1 * U,
    ).named("l05b_nudt18_oxo_dadp_hydrolysis"),
    OxoGuanylateRecharge(
        mobile=kinase, donor=atp_c, spent=adp_c, acceptor=damaged, product=oxo8_datp,
    ).named("l05b_ndpk_oxo_dadp_recharge"),
    Access(pool=damaged).named("l05b_oxo8_dadp_access"),
)
# This monophosphate is counted apart from the one the triphosphate route
# in l05b_nudt1_oxo8_datp produces, so the two entry points to the same
# lesion stay separable. Compare NUDT18 raised or lowered with the
# peroxide pool loaded: either the lesion leaves at the diphosphate, or
# it is recharged and NUDT1 has to catch it at the triphosphate instead.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
