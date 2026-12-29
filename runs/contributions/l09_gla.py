"""P06280 RHEA:21112, PMIDs 10838196 and 8804427. Track one
lysosomal membrane Gb3Cer cohort. Reactome R-HSA-1606312 supports the
next beta-galactosidase step on saposin-presented LacCer. Assume
rapid presentation to each hydrolase and access of the GlcCer
product to the existing lumen-facing GBA1/ATP10B cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_galc import sugar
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
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    cleave = cycle(rate=turnover * enzyme * substrate / (half + substrate),
                   per_cycle=[move(1, substrate, residual), form(1, galactose)])


gla = cell.stock(lysosome, "active_alpha_galactosidase_a", U)
glb1 = cell.stock(lysosome, "active_glb1", U)
gb3 = cell.stock(lysosome, "gb3cer", U)
laccer = cell.stock(lysosome, "lactosylceramide", U)
parts: tuple[Component, ...] = (
    TerminalGalactose(enzyme=gla, substrate=gb3, residual=laccer, galactose=sugar).named("gla_gb3"),
    TerminalGalactose(enzyme=glb1, substrate=laccer, residual=glc_in, galactose=sugar).named("glb1_laccer"),
    *(synthesis(s, 0.05 * U / T, source="Assume effective delivery matching GALC.") for s in (gla, glb1)),
    *(degradation(s, 0.05 / T, source="Borrow GALC lifetime of 20 T.") for s in (gla, glb1)),
)
# Two tracked galactoses per Gb3 and one per LacCer before export.
start: dict[Stock, Quantity] = {gla: 1 * U, glb1: 1 * U, gb3: 0 * U, laccer: 0 * U}
