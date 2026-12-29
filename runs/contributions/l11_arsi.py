"""Optional mature ER ARSI pulse uses existing COPII before hydrolysis.

Count a generic extracellular aryl sulfate only. Neither cholesterol
sulfate nor lysosomal substrates are assumed accessible. Each phenol
formed adds one sulfate to the outside inventory shared with SULF1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l11_copii as coat
from runs.contributions.l08_sulf1 import sulfate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecretedArylsulfatase(Component):
    source = (
        "Q5FYB1 row 465803 TAS. PMID 19262745 retinal cell culture, "
        "SUMF1-dependent activity at neutral pH in secretion medium. "
        "Assume preactivated ER cohort and catalysis only after secretion. "
        "Buffered water and calcium. No physiological ester identity "
        "inferred. Borrow 2 T post-Golgi delivery from l11_copii and "
        "assume 1 T clearance of dilute tracer at unit delivered enzyme."
    )
    golgi: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    phenol: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    dispatch = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    secrete = flow(source=golgi, target=active, rate=dispatch * golgi)
    cleave = cycle(
        rate=activity * active * ester,
        per_cycle=[move(1, ester, phenol), form(1, released)], publish_extent=True,
    )


er = cell.stock(cytosol, "er_mature_arsi", U)
loaded = cell.stock(cytosol, "copii_arsi", U)
outbound = cell.stock(cytosol, "outbound_arsi", U)
golgi = cell.stock(cytosol, "golgi_arsi", U)
active = cell.stock(cytosol, "external_active_arsi", U)
ester = cell.stock(cytosol, "external_aryl_sulfate_tracer", U)
phenol = cell.stock(cytosol, "external_phenol_tracer", U)
export = coat.Budding(
    cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("arsi_export")
hydrolysis = SecretedArylsulfatase(
    golgi=golgi, active=active, ester=ester, phenol=phenol, released=sulfate,
)
supply = synthesis(er, 0 * U / T, source="Optional ER input after SUMF1 maturation.")
loss = degradation(active, 0.1 / T, source="Borrow 10 T effective extracellular SULF1 lifetime.")
parts: tuple[Component, ...] = (export, hydrolysis, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, loaded, outbound, golgi, active, ester, phenol)}
