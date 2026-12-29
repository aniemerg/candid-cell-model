"""P06280 RHEA:21112, PMIDs 10838196 and 8804427. Track one
lysosomal membrane Gb3Cer cohort. Reactome R-HSA-1606312 supports the
next beta-galactosidase step on saposin-presented LacCer. Presentation
is no longer assumed rapid: both arms now read the saposin B pool
l10_saposin_b owns, as the comment on the component explains. Assume
access of the GlcCer product to the existing lumen-facing GBA1/ATP10B
cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_galc import sugar
from runs.contributions.l10_saposin_b import saposin_b
from runs.contributions.l12_atp10b import glc_in
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TerminalGalactose(Component):
    source = (
        "One galactose per cleavage. Borrow GALC 1 U half-response "
        "and 1/T turnover for both enzymes, without attributing a "
        "preference to either linkage. Buffer water, assume acidic "
        "lumen and rapid equilibration of free galactose anomers."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    galactose: Stock = reads_amount(U)
    # R-HSA-1605736 names the substrate PSAP(195-273):Gb3Cer:PE, the
    # saposin B complex, and PMID 8804427 measured that of the activator
    # proteins only saposin B stimulates degradation of Gb3Cer by
    # recombinant human alpha-galactosidase in a detergent-free liposomal
    # system. The presentation assumed rapid above is now an occupancy of
    # the saposin B pool l10_saposin_b owns, which this file only reads,
    # so no allocation is taken and the activator is not consumed. The
    # 0.1 U half-occupancy is assumed and chosen low, leaving the factor
    # near 0.91 at that pool's 1 U reference, so the rates landed here are
    # essentially unchanged and the gate bites when saposin B falls.
    activator: Stock = reads_amount(U)
    presentation = parameter(0.1 * U, within=(0.001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    cleave = cycle(rate=turnover * enzyme * substrate / (half + substrate)
                   * activator / (presentation + activator),
                   per_cycle=[move(1, substrate, residual), form(1, galactose)])


gla = cell.stock(lysosome, "active_alpha_galactosidase_a", U)
glb1 = cell.stock(lysosome, "active_glb1", U)
gb3 = cell.stock(lysosome, "gb3cer", U)
laccer = cell.stock(lysosome, "lactosylceramide", U)
parts: tuple[Component, ...] = (
    TerminalGalactose(enzyme=gla, substrate=gb3, residual=laccer, galactose=sugar,
                      activator=saposin_b).named("gla_gb3"),
    TerminalGalactose(enzyme=glb1, substrate=laccer, residual=glc_in, galactose=sugar,
                      activator=saposin_b).named("glb1_laccer"),
    *(synthesis(s, 0.05 * U / T, source="Assume effective delivery matching GALC.") for s in (gla, glb1)),
    *(degradation(s, 0.05 / T, source="Borrow GALC lifetime of 20 T.") for s in (gla, glb1)),
)
# Two tracked galactoses per Gb3 and one per LacCer before export.
start: dict[Stock, Quantity] = {gla: 1 * U, glb1: 1 * U, gb3: 0 * U, laccer: 0 * U}
