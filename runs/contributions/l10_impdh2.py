"""Inducible IMPDH2 and guanylate feedback on both IMP dehydrogenases.

Reactome R-HSA-73794, cytosol, catalysts IMPDH1 or IMPDH2. PMID
7903306, purified recombinant human tetramers at 37 C: Km for IMP
18 and 9.3 micromolar and for NAD 46 and 32 micromolar, kcat 1.5
and 1.3 per second for types I and II. Type II is the inducible
isoform. l12_impdh1 carries type I and omitted feedback. Add the
type II cohort and the regulator.

Regulator. PMID 26558346 shows that guanine nucleotides bind the
Bateman domain and inhibit eukaryotic IMPDHs allosterically, with
adenine nucleotides competing at the same domain. Close each isoform
with cytosolic GTP and reopen it with ATP. PMID 31999252 reports that
IMPDH2 filaments are less sensitive to this feedback. Filaments are
not modeled.

Limits. IMP shared with ADSS2 and GMPR, NAD, and now the open share
of enzyme. Next uses. XMP feeds GMPS, then GUK1 and the NDPK pair of
l10_ndpk_gdp return it as GTP, which closes IMPDH. Falling GTP opens
enzyme and pulls IMP away from the adenylate branch.

Rest state. At the default 1 U GTP and 1 U ATP one IMPDH1 unit is
open and one closed. l12_impdh1 now supplies both, so its flux
starts where it was. IMPDH2 is absent by default. Compare XMP, GMP
and AMP output at 0 and 1 U IMPDH2, and after a GTP drop. GTP and
ATP are read, not held. Implemented from the equations. No run has
exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_glud1_gtp import PurineGate
from runs.contributions.l12_impdh1 import imp, impdh1, xmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeTwoOxidation(Component):
    source = (
        "PMID 7903306. Same form as l12_impdh1, unsaturated IMP and "
        "saturable NAD at its local 100 micromolar/U. Measured NAD Km "
        "gives a 0.32 U half point. Scale the type I coefficient of "
        "0.73/(U T) by the measured kcat/Km ratio for IMP, 1.68, giving "
        "1.22/(U T). The ratio is measured in vitro. The base coefficient "
        "stays illustrative. Product inhibition by XMP and NADH is left "
        "out. Water, protons and potassium implicit."
    )
    enzyme: Stock = reads_amount(U)
    imp: Stock = reads_amount(U)
    xmp: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    half = parameter(0.32 * U, within=(0.001, 1000))
    oxidation = parameter(1.22 / (U * T), nonnegative=True)
    oxidize = cycle(rate=oxidation * enzyme * imp * nad / (half + nad),
                    per_cycle=[spend(1, imp), spend(1, nad), form(1, xmp), form(1, nadh)],
                    publish_extent=True)


class GuanylateFeedback(PurineGate):
    source = (
        "PMID 26558346, with PMID 31999252 for the human type II enzyme. "
        "Direction and adenine antagonism are measured in vitro. No "
        "inhibition constant is transferred. Reuse the l10_glud1_gtp "
        "gate, half closed at 1 U GTP and 1 U ATP, 0.5/(U T) closing "
        "and 0.25/T opening doubled at 1 U ATP. Nondepleting binding. "
        "Equal settings for both isoforms. GDP is not read separately."
    )


impdh2 = cell.stock(cytosol, "active_impdh2", U)
closed_one = cell.stock(cytosol, "gtp_closed_impdh1", U)
closed_two = cell.stock(cytosol, "gtp_closed_impdh2", U)
parts: tuple[Component, ...] = (
    TypeTwoOxidation(enzyme=impdh2, imp=imp, xmp=xmp, nad=nad,
                     nadh=nadh).named("l10_impdh2_oxidation"),
    GuanylateFeedback(opened=impdh1, closed=closed_one, inhibitor=gtp,
                      activator=atp_c).named("l10_impdh1_gtp_gate"),
    GuanylateFeedback(opened=impdh2, closed=closed_two, inhibitor=gtp,
                      activator=atp_c).named("l10_impdh2_gtp_gate"),
    Access(pool=impdh2).named("l10_impdh2_open_access"),
    Access(pool=closed_one).named("l10_impdh1_closed_access"),
    Access(pool=closed_two).named("l10_impdh2_closed_access"),
    synthesis(impdh2, 0 * U / T, source="Optional inducible cohort of proliferating or activated cells."),
    degradation(impdh2, 0.05 / T, source="Borrow the 20 T lifetime of IMPDH1."),
    degradation(closed_one, 0.05 / T, source="Retire closed IMPDH1 at the open rate of l12_impdh1."),
    degradation(closed_two, 0.05 / T, source="Retire closed IMPDH2 at its open rate."),
)
# Resting closed share of IMPDH1 at default GTP and ATP, supplied by l12_impdh1.
start: dict[Stock, Quantity] = {impdh2: 0 * U, closed_one: 1 * U, closed_two: 0 * U}
