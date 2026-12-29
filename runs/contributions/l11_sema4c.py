"""At matched TMEM260 and ER PLXNB2 vary neighboring SEMA4C.
Compare PDZ-RhoGEF recruitment by PLXNB1 and DIAPH1 use. Both
contacts hold two glycosylated receptor chains, one ligand dimer
and, only after recruitment, one GEF.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_plxnb1 import reserve, membrane, signal, gdp, gtp
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_tmem260 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SemaphorinContact(Component):
    source = (
        "Q9C0C4 PMID 17554007 Sema4C interaction with plexin-B2 "
        "and RhoA response. Assume apposed ligand dimer recruits "
        "two delivered PLXNB2 chains. Borrow PDZ-RhoGEF selection, "
        "1 T unit occupations, 2 T dwell and nucleotide exchange "
        "from PLXNB1. Assume ligand release after GEF departure. "
        "Use preexisting GEF reserve and RhoA turnover."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * ligand * receptor * receptor,
                 per_cycle=[move(1, ligand, pair), spend(2, receptor)])
    release = cycle(rate=off * pair, per_cycle=[move(1, pair, ligand), form(2, receptor)])
    dock = cycle(rate=recruitment * pair * factor, per_cycle=[move(1, pair, recruited), spend(1, factor)])
    depart = cycle(rate=off * recruited, per_cycle=[move(1, recruited, pair), form(1, factor)])
    activate = cycle(rate=exchange * recruited * resting * donor,
                     per_cycle=[move(1, resting, active), move(1, donor, displaced)], publish_extent=True)


ligand, pair, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "contact_sema4c_dimer", "sema4c_plxnb2_pair", "sema4c_plxnb2_pdzrhogef",
))
parts: tuple[Component, ...] = (
    SemaphorinContact(ligand=ligand, receptor=surface, pair=pair, factor=reserve, recruited=held,
                      resting=membrane, active=signal, donor=gtp, displaced=gdp),
    Access(pool=pair).named("sema4c_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
