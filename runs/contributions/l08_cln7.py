"""Optional iodide tracer in the existing lysosomal chloride pulse.

Q8NHS3 rows 559597, 559598, 559611. PMID 34910516 Fig 2 and halide
substitutions in endolysosomal recordings support a channel permeable to
both anions. Do not infer stoichiometric exchange, obligatory cotransport
or a fixed physiological direction. Use independent passive paths under
fixed voltage and buffered countercharge. Compare net outward fluxes
(exit minus entry) and the chloride left for SLC12A9.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_slc12a9 import chloride
from runs.contributions.l08_zinc import lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HalideChannel(Component):
    source = (
        "PMID 34910516. Assume lumen has one fifth the effective volume "
        "of the cytosolic reference pool at zero voltage bias. Thus equal "
        "amounts favor outward transfer until activities equilibrate. "
        "Choose initial chloride exit comparable to SLC12A9 at 1 U each. "
        "Borrow only the higher permeability ranking of iodide, with a "
        "synthetic 1.5-fold contrast. Ignore voltage-dependent rectification."
    )
    channel: Stock = reads_amount(U)
    lumen_cl: Stock = reads_amount(U)
    cyt_cl: Stock = reads_amount(U)
    lumen_i: Stock = reads_amount(U)
    cyt_i: Stock = reads_amount(U)
    permeability = parameter(0.25 / (U * T), nonnegative=True)
    relative = parameter(1.5, nonnegative=True)
    volume_ratio = parameter(0.2, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(lumen_cl, capacity=ceiling * lumen_cl, grant=proportional)
    _cl = permeability * channel
    _i = _cl * relative
    cl_exit = flow(source=lumen_cl, target=cyt_cl, rate=_cl * lumen_cl, publish_total=True)
    cl_entry = flow(source=cyt_cl, target=lumen_cl, rate=_cl * volume_ratio * cyt_cl, publish_total=True)
    i_exit = flow(source=lumen_i, target=cyt_i, rate=_i * lumen_i, publish_total=True)
    i_entry = flow(source=cyt_i, target=lumen_i, rate=_i * volume_ratio * cyt_i, publish_total=True)


channel = cell.stock(lysosome, "active_cln7", U)
luminal_iodide = cell.stock(lysosome, "iodide", U)
iodide = cell.stock(cytosol, "iodide", U)
transport = HalideChannel(channel=channel, lumen_cl=chloride, cyt_cl=chloride_in,
                          lumen_i=luminal_iodide, cyt_i=iodide)
supply = synthesis(channel, 0.1 * U / T, source="Assume replacement at 1 U active channel.")
loss = degradation(channel, 0.1 / T, source="Assume same 10 T lifetime as lysosomal SLC12A9.")
parts: tuple[Component, ...] = (transport, supply, loss)
# Defined zero added iodide. Seed either side to observe direction reversal.
start: dict[Stock, Quantity] = {channel: 1 * U, luminal_iodide: 0 * U, iodide: 0 * U}
