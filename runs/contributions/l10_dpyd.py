"""Hepatic reductive pyrimidine breakdown before beta-alanine release.

At matched uridine compare UPP2 reversal and UPB1 turnover across
DPYD inputs. The C4N2 skeleton stays intact through ring opening.
Each reduced ring regenerates one NADP+. UPB1 subsequently releases
one carbon and one nitrogen as CO2 and ammonium.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_upp2 import uracil
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_upb1 import substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UracilReduction(Component):
    source = (
        "Q12882 RHEA:18093 in catabolic direction. PMID 1512248 "
        "purified human liver DPYD apparent uracil Km 4.9 micromolar "
        "at UPP2 scale 100 micromolar/U. Assume intact flavin and "
        "iron centers, 1 U NADPH midpoint and 1/T maximum without "
        "converting mass-specific Vmax. Human DPYS EC 3.5.2.2 ring "
        "opening at assumed 1 U/T for unit pools. Select low-product "
        "interval with zinc loaded and water and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    _capacity = turnover * enzyme * reduced / (1 * U + reduced)
    reduce = cycle(rate=_capacity * base / (0.049 * U + base),
                   per_cycle=[move(1, base, ring), move(1, reduced, oxidized)], publish_extent=True)
    open_ring = cycle(rate=hydrolysis * hydrolase * ring,
                      per_cycle=[move(1, ring, opened)], publish_extent=True)


dpyd = cell.stock(cytosol, "active_dpyd_sites", U)
dpys = cell.stock(cytosol, "active_dpys_sites", U)
ring = cell.stock(cytosol, "dihydrouracil", U)
route = UracilReduction(enzyme=dpyd, hydrolase=dpys, base=uracil, ring=ring,
                        opened=substrate, reduced=nadph, oxidized=nadp)
parts: tuple[Component, ...] = (
    route, Access(pool=uracil).named("cytosolic_uracil_access"),
    *(part for enzyme in (dpyd, dpys) for part in (
        synthesis(enzyme, 0 * U / T, source="Conditional hepatic cohort only."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T active lifetime relative to 1 T turnover."),
    )),
)
start: dict[Stock, Quantity] = {dpyd: 0 * U, dpys: 0 * U, ring: 0 * U}
