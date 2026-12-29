"""P10253, Reactome R-HSA-70221. PMCID PMC4802397, human glycogen
metabolism. Pool mature 70 and 76 kDa enzyme. Select one accessible
alpha-1,4-linked terminal glucosyl tracer per already sealed cargo
patch. Untracked polymer remains after cleavage. Exclude branch points.
Compare recovered glucose and hexokinase demand via SLC45A1 in
the existing neuronal scenario. Count the tracer in carrier, delivered
glycogen, free glucose and downstream phosphorylated products.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l09_phagophore as ph
from runs.contributions.l11_slc45a1 import lumen, lysosome, acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcidGlucosidase(Component):
    source = (
        "Assume saturable exposure of nonreducing ends. Use a 1 U "
        "tracer midpoint and 1 U acid midpoint as illustrative scales, "
        "not a pH conversion. Set maximum to 1/T as for lysosomal "
        "bulk digestion at unit load. Buffer water. Catalytic acidity "
        "is permissive without net proton use."
    )
    enzyme: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    threshold = parameter(1 * U, within=(0.001, 1000))
    cleave = cycle(rate=turnover * enzyme * ends / (half + ends) * acid / (threshold + acid),
                   per_cycle=[move(1, ends, glucose)], publish_extent=True)


sealed = cell.stock(cytosol, "sealed_glycogen_tracer", U)
ends = cell.stock(lysosome, "glycogen_terminal_glucosyl", U)
enzyme = cell.stock(lysosome, "mature_acid_alpha_glucosidase", U)
parts: tuple[Component, ...] = (
    ph.AutophagicDelivery(closed=sealed, ready=ph.ready, cis=ph.cis, delivered=ends,
                          outer=ph.outer, available=ph.lys.ready,
                          spent=ph.lys.spent).named("glycogen_delivery"),
    AcidGlucosidase(enzyme=enzyme, ends=ends, glucose=lumen, acid=acid),
    synthesis(enzyme, 0.1 * U / T, source="Effective mature delivery matching SLC45A1 scale."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T lysosomal hydrolase lifetime."),
)
start: dict[Stock, Quantity] = {sealed: 0 * U, ends: 0 * U, enzyme: 1 * U}
