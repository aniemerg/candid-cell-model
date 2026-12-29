"""Optional cytosolic access competes with onward GalCer delivery.

Q9H227 row 678833 (IDA), RHEA:14297, PMID 17595169 and UniProt Q9H227
catalytic activity support GalCer cleavage by active GBA3. The in vivo
flux is uncertain. Respect the conflicting GlcCer annotations including
NOT row 678830 by leaving GlcCer outside this comparison. Model only
a state expressing functional enzyme.

UGT8 releases GalCer on the luminal ER side. Permit delivery to the
Golgi GAL3ST1 pool. Never expose a luminal substrate directly to a
cytosolic enzyme. An optional exchange with a cytosol-facing fraction
is a hypothesis. At fixed UGT8 donor and exchange compare sulfatide
production with different GBA3 inputs. Count GalCer on both faces,
Golgi GalCer, sulfatide and released galactose as galactosyl equivalents.
Ceramide returns to the common ER lipid pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_gal3st1 import galcer as golgi
from runs.contributions.l05_ugt8 import galcer
from runs.contributions.l12_osbp import er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GalcerPartition(Component):
    source = (
        "Q9H227 GO:0004336. Illustrative 2 T transit to Golgi. No imposed "
        "leaflet exchange in the reference. Assume symmetric first-order "
        "exchange when enabled and 1/T hydrolysis at unit active enzyme. "
        "Water and transport costs implicit."
    )
    luminal: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ceramide: Stock = reads_amount(U)
    galactose: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(0 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=luminal, target=golgi, rate=transit * luminal, publish_total=True)
    expose = flow(source=luminal, target=accessible, rate=exchange * luminal)
    return_lipid = flow(source=accessible, target=luminal, rate=exchange * accessible)
    cleave = cycle(
        rate=activity * enzyme * accessible,
        per_cycle=[spend(1, accessible), form(1, ceramide), form(1, galactose)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_gba3", U)
accessible = cell.stock(cytosol, "er_cytosolic_galcer", U)
galactose = cell.stock(cytosol, "galactose", U)
route = GalcerPartition(
    luminal=galcer, accessible=accessible, golgi=golgi, enzyme=active, ceramide=er, galactose=galactose,
)
supply = synthesis(active, 0.01 * U / T, source="Assume steady supply at 0.2 U active enzyme.")
loss = degradation(active, 0.05 / T, source="Illustrative 20 T mean enzyme lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0.2 * U, accessible: 0 * U, galactose: 0 * U}
