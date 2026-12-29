"""Q53GD3. Apical colonic SLC44A4, intact thiamine diphosphate (TPP).
PMID 24379411, human transporter expressed in ARPE19, Na-independent
uptake with apparent Km 0.17 ± 0.064 micromolar. Assume 1 micromolar
per U specifically for the effective luminal TPP volume. Protein-mass
normalized Vmax cannot set turnover per surface carrier here.

Use the l06_tpk1 apo-PDC comparison with no free thiamine, equal bath
TPP and varied surface carrier. Uptake supplies SLC25A19 without the
UTP cost of activation. Bath + cytosol + matrix free TPP + cumulative
PDC loading stays constant in this pulse when activation is absent.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_tpk1 import tpp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ColonicTpp(Component):
    source = (
        "Assume a short inward pulse with buffered acidic lumen and "
        "maintained energization. Proton coupling unresolved. Do not "
        "apply the choline exchange equation to TPP. Set maximal turnover "
        "to match SLC25A19 at unit carrier and unit substrates."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    km = parameter(0.17 * U, within=(0.001, 1000))
    maximum = parameter(1 / T, nonnegative=True)
    uptake = flow(source=lumen, target=inside, rate=maximum * carrier * lumen / (km + lumen),
                  publish_total=True)


carrier = cell.stock(cytosol, "apical_slc44a4", U)
lumen = cell.stock(cytosol, "thiamine_diphosphate_outside", U)
route = ColonicTpp(carrier=carrier, lumen=lumen, inside=tpp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional surface pulse."),
    degradation(carrier, 0.05 / T, source="Borrow TPP mitochondrial carrier lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, lumen: 0 * U}
