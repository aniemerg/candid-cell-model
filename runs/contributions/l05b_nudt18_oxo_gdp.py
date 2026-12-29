"""R-HSA-2395873. NUDT18 on 8-oxo-GDP, the diphosphate NUDT1 leaves
behind, against the kinase that would send it back.

The enzyme is already in the cell for a different activity: l03_nudt18
hydrolyzes farnesyl and geranylgeranyl diphosphate with active cytosolic
NUDT18 and owns that pool, its supply and its loss. Its oxidized
nucleotide activity, which is what this enzyme is named MTH3 for, was
not implemented, and the substrate was sitting unused: the ribo branch
of l11_nudt1 forms 8-oxo-GDP and nothing consumed it.

Measured. Takagi, Sekiguchi and colleagues 2012, J Biol Chem, PMID
22556419, PMC3375575, recombinant human MTH3, Table 1: Km about 11.7
micromolar for 8-oxo-GDP and 10.7 for 8-oxo-dGDP, with near-equal
efficiency on the two, which is the contrast they draw with MTH1 and
MTH2. Their division of labour is now visible in this cell: MTH1
cleaves the oxidized triphosphate and hardly touches the diphosphate,
which is what l11_nudt1 does here, while MTH3 is specific for the
diphosphate, which is what this module adds. Mapped at the 10 micromolar
per substrate U scale l03_nudt18 states for this enzyme, the Km is
1.17 U here, beside its measured 1.88 U for FPP and 1.79 U for GGPP,
which enter this branch's denominator as competing substrates.

Assumed. The relative turnover. That paper reports Vmax per milligram
while l03_nudt18 anchors its prenyl branch on a kcat of 0.52 per second
set to 1/T, and the two cannot be compared without the enzyme's
molecular mass and purity, so this branch is placed at the same 1/T
reference. The measured quantity here is the Km and the near-equality of
the two diphosphates, not the speed. A later study found poor NUDT18
activity on oxidized triphosphates and argued MTH1 is the main
sanitizer; it tested triphosphates, so it does not bear on this
diphosphate step, and no claim is made here about which enzyme dominates
in a cell.

The branch point, which is the answer to what limits the step. What
reaches this enzyme depends on what the nucleoside diphosphate kinase
does first. The premise of the event and of that paper is that the
diphosphate is an intermediate: recharged, it becomes the mutagenic
triphosphate again. Both fates are built, from the same pool and with
material accounted on both: this hydrolysis takes it to the
monophosphate and returns one phosphate to the cytosolic pool l10_nak
owns, while the kinase component of l10_ndpk_dt, reused unchanged, spends
one ATP from l10_exchange to send it back to the 8-oxo-GTP pool
l11_nudt1 owns, where that module's ribo branch can cut it to
8-oxo-GDP once more. The cycle costs one ATP each time round, and
raising NUDT18 is what breaks it.

Boundaries. The monophosphate is a terminal tally, as the oxidized
monophosphates of l11_nudt1 and the sibling modules are: its
dephosphorylation to the nucleoside and excretion are not modeled, so it
is not returned to the guanylate inventory. The deoxy diphosphate, which
that paper measured alongside, is a separate Reactome event and is left
for its own author; only the ribonucleotide is built here. Magnesium and
water buffered, as in l03_nudt18.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_dolichol import fpp
from runs.contributions.l02_glycan import kinase
from runs.contributions.l03_nudt18 import active as nudt18
from runs.contributions.l05_ggtase import ggpp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_ndpk_dt import NdpKinaseReturn
from runs.contributions.l11_nudt1 import diphosphate as oxo_gdp, ribo as oxo_gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OxoGuanylateDiphosphatase(Component):
    source = (
        "PMID 22556419 Table 1 for the constant: Km 11.7 micromolar for "
        "8-oxo-GDP with recombinant human MTH3, mapped at the 10 "
        "micromolar per U scale l03_nudt18 states, giving 1.17 U. "
        "Measured there too: near-equal efficiency on 8-oxo-GDP and "
        "8-oxo-dGDP, and specificity for the diphosphates over the "
        "triphosphate that MTH1 handles. Borrowed from l03_nudt18, the "
        "owner of this enzyme pool: its 1/T reference turnover and the "
        "measured 1.88 and 1.79 U prenyl diphosphate constants, which "
        "appear here as competing substrates for one site, as that "
        "module assumes. Assumed: that this branch runs at the same 1/T "
        "reference, because the two papers report in units that cannot be "
        "compared without the enzyme's mass and purity. The enzyme is "
        "read and retained rather than occupied, as there, so no "
        "enzyme-substrate complex is counted. The denominator cannot "
        "vanish: the Km is positive. One monophosphate and one phosphate "
        "per turnover, with magnesium and water buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    prenyl_short: Stock = reads_amount(U)
    prenyl_long: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1.17 * U, within=(0.001, 1000))
    short_half = parameter(1.88 * U, within=(0.001, 1000))
    long_half = parameter(1.79 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=turnover * enzyme * substrate / (
            half * (1 + prenyl_short / short_half + prenyl_long / long_half) + substrate
        ),
        per_cycle=[spend(1, substrate), form(1, monophosphate), form(1, pi)],
        publish_extent=True,
    )


class OxoGuanylateRecharge(NdpKinaseReturn):
    source = (
        "The competing fate, reused unchanged from l10_ndpk_dt with its "
        "1/(U U T) efficiency and its mobile NDPK cohort from l02_glycan: "
        "one ATP spent, one 8-oxo-GDP raised to 8-oxo-GTP, with both "
        "adenylate and oxidized guanylate totals conserved. Assumed: that "
        "the kinase treats the oxidized diphosphate like its normal "
        "substrates, with no discrimination, which is the conservative "
        "direction for a sanitation question and is what makes this "
        "branch worth building. No measured specificity for the oxidized "
        "nucleotide was found, so it is the number to replace first."
    )


# Declared and owned here: only the monophosphate. The enzyme keeps its
# owner (l03_nudt18, with its one supply and loss), the prenyl substrates
# l02_dolichol and l05_ggtase, the NDPK cohort l02_glycan, the adenylates
# l10_exchange, the phosphate l10_nak, and the oxidized guanine
# nucleotides l11_nudt1, where the policy for the two components now
# drawing on 8-oxo-GDP sits with its declaration.
monophosphate = cell.stock(cytosol, "oxo_gmp", U)
parts: tuple[Component, ...] = (
    OxoGuanylateDiphosphatase(
        enzyme=nudt18, substrate=oxo_gdp, prenyl_short=fpp, prenyl_long=ggpp,
        monophosphate=monophosphate, pi=phosphate_c,
    ).named("l05b_nudt18_oxo_gdp_hydrolysis"),
    OxoGuanylateRecharge(
        mobile=kinase, donor=atp_c, spent=adp_c, acceptor=oxo_gdp, product=oxo_gtp,
    ).named("l05b_ndpk_oxo_gdp_recharge"),
)
# Supply 8-oxo-GTP with NUDT1 present so the diphosphate appears, then
# compare NUDT18 raised or lowered at matched NDPK: either the oxidized
# guanylate leaves the pool as a monophosphate, or it cycles back to the
# triphosphate at one ATP per round. Illustrative: the turnover anchor
# and the kinase's indifference to the lesion are both assumed.
start: dict[Stock, Quantity] = {monophosphate: 0 * U}
