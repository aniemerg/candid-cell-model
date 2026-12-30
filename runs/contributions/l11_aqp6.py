"""Optional vesicular buffering of the CO2 already produced by BBOX1.

The lumen is a state label in the cytosol inventory. Count carbon in gas,
lumen and bicarbonate together. Their sum changes only with outside inputs
such as BBOX1 decarboxylation. No proposed co-ion is debited.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GasExchange(Component):
    source = (
        "Q13520 rows 405512 and 405524 (ISS). DOI 10.1152/ajpcell.00033.2013 "
        "uses oocyte surface pH as a proxy including rat AQP6 constructs. "
        "Human vesicular conductance remains hypothetical. Assume passive "
        "CO2 permeability independent of anion flux. Lumen effective volume "
        "one tenth cytosol gives equal opposing rates at one tenth the gas "
        "amount. Choose a 1 T lumen equilibration scale at unit channel. "
        "Only incremental channel exchange is tracked."
    )
    channel: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    enter = flow(source=cyt, target=lumen, rate=permeability * channel * cyt)
    leave = flow(source=lumen, target=cyt, rate=10 * permeability * channel * lumen)


class Hydration(Component):
    source = (
        "Human UniProt P00918 Function, reversible CO2 hydration. Assume "
        "buffered protons and water. Illustrative 10:1 bicarbonate-to-gas "
        "ratio under fixed buffering. Assume hydration tenfold faster than "
        "vesicle entry at unit active pools and a combined cytosolic "
        "clearance ceiling of twice that hydration hazard."
    )
    enzyme: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    bicarbonate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(cyt, capacity=ceiling * cyt, grant=proportional)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # Apply identical attenuation to the two directions of a reversible step.
    # CA2 P00918, human apparent Km 9.3 mM for CO(2), PMID 4994926, 7761440.
    # Assume 1000 micromolar per U for co2. Retain the original low-substrate slope.
    apparent_ca2_cyt = parameter(9.3 * U, within=(1e-8, 100000))
    hydrate = flow(source=cyt, target=bicarbonate, rate=(activity * enzyme * cyt)
                 * apparent_ca2_cyt / (apparent_ca2_cyt + cyt), publish_total=True)
    reverse = flow(source=bicarbonate, target=cyt, rate=(0.1 * activity * enzyme * bicarbonate)
                 * apparent_ca2_cyt / (apparent_ca2_cyt + cyt))


channel = cell.stock(cytosol, "vesicular_aqp6", U)
lumen = cell.stock(cytosol, "vesicular_co2", U)
enzyme = cell.stock(cytosol, "active_ca2", U)
bicarbonate = cell.stock(cytosol, "bicarbonate", U)
exchange = GasExchange(channel=channel, cyt=gas, lumen=lumen)
reaction = Hydration(enzyme=enzyme, cyt=gas, bicarbonate=bicarbonate)
# The cytosolic bicarbonate declared here is drawn by the reverse
# hydration above, by CA1 and CA3, by the AE3, NDCBE, NBCn2, NBCe1,
# prestin, SLC26A3 and BEST4 routes, by YRDC, ACACB and ADCY10, and now
# by the band 3 exchange in l08b_slc4a1_exchange. It had no policy at
# all; its one policy belongs here with the declaration, on the same
# proportional 2/T ceiling used for the gas above.
parts: tuple[Component, ...] = (
    exchange, reaction, Access(pool=bicarbonate).named("cytosolic_bicarbonate_access"),
    synthesis(enzyme, 0 * U / T, source="Pulse of mature CA2 only unless supply is specified."),
    degradation(enzyme, 0.05 / T, source="Synthetic 20 T lifetime exceeds gas exchange time."),
    synthesis(channel, 0 * U / T, source="Optional preassembled vesicular channel pulse."),
    degradation(channel, 0.05 / T, source="Borrow the CA2 comparison lifetime for channel loss."),
)
# Enable by supplying active CA2 and varying initial channel in that background.
start: dict[Stock, Quantity] = {s: 0 * U for s in (channel, lumen, enzyme, bicarbonate)}
