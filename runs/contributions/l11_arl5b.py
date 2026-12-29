"""Supplemental ARL5B pulse draws on the same GTP as eIF2B.

Compare an initially GDP-loaded population with one already GTP-loaded.
Both starts supply one bound nucleotide per ARL5B. The default omits this
additional GTPase cohort. GARP redistribution follows active ARL5B with
an independent residual route. No degradation over a single recruitment
pulse for either ARL5B or GARP.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_bloc3 import BlocExchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GarpRecruitment(Component):
    source = (
        "R03 Q96KC2 rows 618080 (IMP), 845697 (IBA). PMID 25795912: "
        "HeLa cells redistribute GARP to cytosol on ARL5B depletion. "
        "Use positive recruitment with residual access from other factors. "
        "Approximate encounters with membrane ARL5B-GTP by a linear "
        "enhancement and assume no lasting sequestration of ARL5B. "
        "Choose basal and assisted unit-input hazards below and above "
        "a synthetic two-T residence time's inverse, respectively."
    )
    active: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    basal = parameter(0.1 / T, nonnegative=True)
    assisted = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = flow(
        source=soluble, target=membrane, rate=(basal + assisted * active) * soluble,
        publish_total=True,
    )
    detach = flow(source=membrane, target=soluble, rate=release * membrane)


# doi:10.1038/s41467-018-07444-y supports Ragulator-dependent ARL5B
# exchange. Assume sustained amino acid signaling and rapid redistribution
# to the trans-Golgi. Borrow only the nucleotide accounting and synthetic
# timescales of BlocExchange. The GEF here is Ragulator, not BLOC-3.
gef = cell.stock(cytosol, "arl5_accessible_ragulator", U)
resting = cell.stock(cytosol, "arl5b_gdp", U)
active = cell.stock(cytosol, "arl5b_gtp", U)
soluble = cell.stock(cytosol, "soluble_garp", U)
membrane = cell.stock(cytosol, "tgn_garp", U)
switch = BlocExchange(
    gef=gef, inactive=resting, active=active, donor=gtp, displaced=gdp,
).named("arl5b_exchange")
traffic = GarpRecruitment(active=active, soluble=soluble, membrane=membrane)
supply = synthesis(gef, 0.1 * U / T, source="Synthetic active supply balanced at 1 U.")
loss = degradation(gef, 0.1 / T, source="Borrow 10 T lifetime from l10_cyclase.")
parts: tuple[Component, ...] = (
    switch, traffic, supply, loss,
    # Retirement and l09_flcn_checkpoint both draw on free Ragulator.
    Access(pool=gef).named("arl5_ragulator_access"),
)
start: dict[Stock, Quantity] = {
    gef: 1 * U, resting: 0 * U, active: 0 * U, soluble: 1 * U, membrane: 0 * U,
}
