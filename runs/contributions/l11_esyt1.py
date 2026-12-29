"""At equal PLCD1 input vary available E-Syt1. Compare DGKA ATP
use and ER CEPT1 output. Count one PI(4,5)P2 per tether, with one
additional DAG in loaded. Include both membrane pools and loaded in
DAG totals. Neither direction spends ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_plcd1 import calcium, pip2, dag
from runs.contributions.l12_pigg import dag as er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ContactExchange(Component):
    source = (
        "Q9BSJ8 doi:10.1038/ncb3339 calcium and PIP2-dependent "
        "tethering, SMP-mediated transfer in vitro and prolonged "
        "surface DAG after PLC activation in cells lacking E-Syts. "
        "Test direct DAG exchange, one effective lipid slot per tether, "
        "equivalent accessible membrane areas and rapid ER leaflet "
        "equilibration. Equal bidirectional constants at unit input "
        "leave net direction to substrate supply and use. Assume 1 T "
        "encounters and 2 T tether residence after lipid release. "
        "Borrow PLCD1 calcium 1 U midpoint without calcium depletion."
    )
    protein: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    reticulum: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=association * protein * lipid * ca / (1 * U + ca),
                 per_cycle=[move(1, protein, tether), spend(1, lipid)])
    leave = cycle(rate=escape * tether, per_cycle=[move(1, tether, protein), form(1, lipid)])
    from_pm = cycle(rate=capture * tether * surface,
                    per_cycle=[move(1, tether, loaded), spend(1, surface)])
    from_er = cycle(rate=capture * tether * reticulum,
                    per_cycle=[move(1, tether, loaded), spend(1, reticulum)], publish_extent=True)
    to_pm = cycle(rate=release * loaded, per_cycle=[move(1, loaded, tether), form(1, surface)])
    to_er = cycle(rate=release * loaded, per_cycle=[move(1, loaded, tether), form(1, reticulum)],
                  publish_extent=True)


free, tether, loaded = (
    cell.stock(cytosol, name, U) for name in ("er_esyt1", "esyt1_pip2_contact", "esyt1_pip2_dag")
)
parts: tuple[Component, ...] = (
    ContactExchange(protein=free, lipid=pip2, ca=calcium, tether=tether, loaded=loaded, surface=dag, reticulum=er).named("esyt1_contactexchange"),
    Access(pool=free).named("er_esyt1_access"),
    Access(pool=tether).named("esyt1_tether_access"),
    Access(pool=loaded).named("esyt1_dag_access"),
    synthesis(free, 0 * U / T, source="Optional ER transfer-site supply."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime. Hepatocyte half-lives "
                "48.168/49.294 h (PMID 29449567 Data 2 row 1514) do not set T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, tether, loaded)}
