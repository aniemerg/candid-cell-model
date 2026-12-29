"""Q8WWN9 with Q99418. PMID 22085542, MDCK cells: CNK3 and IPCEF1
are made as one protein that binds cytohesin-2 and is required for
HGF-dependent ARF6 activation and migration. Venkateswarlu 2003,
J Biol Chem, reports that IPCEF1 binds the cytohesin-2 coiled coil,
raises its ARF6 exchange activity and moves with it to the plasma
membrane after growth factor stimulation.

Bind free cytohesin-2 to the CNK3-IPCEF1 scaffold and let the pair
exchange GDP for GTP on mobile ARF6 at the surface. Membrane
access needs PI(3,4,5)P3, the lipid the cytohesin PH domain reads,
which stands in for the HGF and PI3K state. Without PIP3 or without
the scaffold the route is off. New surface ARF6-GTP feeds the ARAP2
and ACAP2 resets and recruits more cytohesin-2 in l11_arno_pm.

Cytohesin-2 held by the scaffold is unavailable to Golgi ARF1
docking, surface ARF6-GTP docking and CCDC120 transport. At fixed
cytohesin-2 and PIP3 vary the scaffold and compare surface ARF6-GTP
and Golgi ARF1 exchange. The pair holds one of each protein. Each
exchange takes one free GTP and returns one GDP. PIP3 is read as a
membrane cue and is not consumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_arap2 import active, mobile
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cyth2 import free, gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScaffoldPairing(SkaPairing):
    source = (
        "PMID 22085542 and Venkateswarlu 2003 give the direct "
        "contact, no affinity. Assumed 1:1, 1/(U T) capture and 2 T "
        "residence from the borrowed pairing class."
    )


class ScaffoldedArfSixExchange(Component):
    source = (
        "PMID 22085542 for the requirement in HGF-driven ARF6 "
        "activation. Assumed: only the scaffolded GEF acts on this "
        "ARF6 cohort, 1/(U^2 T) exchange at unit GTP as for "
        "cytohesin-2 on ARF1 in l11_cyth2, and half membrane access "
        "at 1 U PIP3 without depleting it. The fold stimulation by "
        "IPCEF1 is not quantified. GEF and scaffold are retained."
    )
    gef: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    activate = cycle(rate=exchange * gef * resting * donor * lipid / (half + lipid),
                     per_cycle=[move(1, resting, activated), move(1, donor, released)],
                     publish_extent=True)


scaffold = cell.stock(cytosol, "available_cnk3_ipcef1", U)
pair = cell.stock(cytosol, "cnk3_ipcef1_cyth2", U)
parts: tuple[Component, ...] = (
    ScaffoldPairing(first=scaffold, second=free, pair=pair).named("l01_ipcef1_cyth2_pairing"),
    ScaffoldedArfSixExchange(gef=pair, lipid=pip3, resting=mobile, activated=active,
                             donor=gtp, released=gdp).named("l01_ipcef1_arf6_exchange"),
    Access(pool=scaffold).named("l01_cnk3_ipcef1_access"),
    synthesis(scaffold, 0 * U / T, source="Optional CNK3-IPCEF1 supply. No Translation makes it."),
    degradation(scaffold, 0.1 / T, source="Borrow the free cytohesin-2 10 T lifetime. Paired form protected."),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U, pair: 0 * U}
