"""P51993 RHEA:14257 PMIDs 17604274 and 29593094.

Select Golgi FUT6 and accessible unsialylated type 2 LacNAc ends.
Fucose attaches to GlcNAc, distinct from GAL3ST2 at galactose O3.
Limit observation to the first modification in the shared pulse.
No assumption of permanent exclusion of later sulfation. GDP rejoins
CANT1 turnover and donor import competes with core fucosylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_fut8 import lumen, gdp
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.contributions.l12_lactose import modified
from runs.protein_turnover import degradation, synthesis


class LewisXTransfer(CoreM3Step):
    source = (
        "Borrow the one-site transfer law at 1/(U² T) to match FUT8. "
        "Use GAL3ST2 terminal allocation. Protons buffered."
    )


class GolgiFucoseAccess(Component):
    source = "Assume two donor pool equivalents per T across FUT6 and FUT8."
    sugar: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(sugar, capacity=limit * sugar, grant=proportional)


active = golgi_stock("active_fut6")
lex = golgi_stock("lewis_x")
parts: tuple[Component, ...] = (
    GolgiFucoseAccess(sugar=lumen),
    LewisXTransfer(active=active, site=modified, product=lex, donor=lumen, released=gdp),
    synthesis(active, 0.05 * U / T, source="Assume steady Golgi delivery at 1 U."),
    degradation(active, 0.05 / T, source="Borrow FUT8 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, lex: 0 * U}
