"""Q8WWZ3 EDARADD. The death-domain adaptor of ligand-bound EDAR.

Yan et al. 2002 (PMID 11882293, Curr Biol 12:409; the entry
reference, transfected cells): EDARADD binds the EDAR death domain
through its own death domain, binds TRAF1, TRAF2 and TRAF3 through a
TRAF-binding site, and its expression activates NF-kappa-B. Headon et
al. 2001 (Nature 414:913) report the same adaptor and its TRAF2
contact. Morlon, Munnich and Smahi 2005 (Hum Mol Genet 14:3751;
cultured cells): EDARADD binds TAB2 and is found with TAK1 and TRAF6,
and these are needed for NF-kappa-B activation by EDAR.

Recruited partners. Free EDARADD docks 1:1 on an EDA-bound EDAR, an
optional receptor pulse since the cell has no EDAR. The docked
adaptor then holds either one active TRAF2 (l09_traf2 pool) or one
TAB2:TAK1 pair (l09_tab2). One partner per adaptor copy at a time is
assumed. Adaptors cluster, so different copies may hold different
partners and no order between the two is asserted.

Second step affected. TRAF2 at EDARADD is absent from MLST8 K63
marking and the RELL2 relay. A TAB2:TAK1 pair at EDARADD cannot
dissociate, so its TAB2 does not return to hold Beclin 1 and its TAK1
is not offered to TAB3.

Not modeled: TRAF6, whose stocks here are a USP4 editing cohort, and
the kinase cascade to NF-kappa-B, for which the cell has no IKK
stock. Signal output past occupancy is unknown here, not zero.

EDAR and EDARADD are restricted to ectodermal appendage placodes.
Both start absent with zero supply, so the default cell is unchanged.
Compare free TRAF2, MLST8 marking and TAB2 on Beclin at equal EDARADD
across the receptor pulse. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_tab2 import recruited as tab2_tak1
from runs.contributions.l09_traf2 import traf2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DeathDomainPlatform(Component):
    source = (
        "Q8WWZ3, PMID 11882293, Hum Mol Genet 14:3751. No affinity is "
        "reported for any of the three contacts. Assumed: 1/(U T) "
        "encounter and 2 T residence for each, so partner choice "
        "follows the amounts. Partners are returned intact."
    )
    receptor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    with_ligase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    with_pair: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=binding * adaptor * receptor,
                 per_cycle=[move(1, adaptor, docked), spend(1, receptor)], publish_extent=True)
    undock = cycle(rate=off * docked,
                   per_cycle=[move(1, docked, adaptor), form(1, receptor)])
    take_ligase = cycle(rate=binding * docked * ligase,
                        per_cycle=[move(1, docked, with_ligase), spend(1, ligase)], publish_extent=True)
    drop_ligase = cycle(rate=off * with_ligase,
                        per_cycle=[move(1, with_ligase, docked), form(1, ligase)])
    take_pair = cycle(rate=binding * docked * pair,
                      per_cycle=[move(1, docked, with_pair), spend(1, pair)], publish_extent=True)
    drop_pair = cycle(rate=off * with_pair,
                      per_cycle=[move(1, with_pair, docked), form(1, pair)])


receptor, adaptor, docked, with_ligase, with_pair = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "eda_bound_edar", "available_edaradd", "edar_edaradd",
        "edar_edaradd_traf2", "edar_edaradd_tab2_tak1",
    )
)
parts: tuple[Component, ...] = (
    DeathDomainPlatform(receptor=receptor, adaptor=adaptor, docked=docked, ligase=traf2,
                        with_ligase=with_ligase, pair=tab2_tak1,
                        with_pair=with_pair).named("l05b_edaradd_platform"),
    Access(pool=adaptor).named("l05b_edaradd_access"),
    synthesis(adaptor, 0 * U / T, source="Optional placode EDARADD supply. No Translation makes it."),
    degradation(adaptor, 0.05 / T, source="Assume 20 T lifetime of free EDARADD."),
)
# The ligand-bound receptor is a finite pulse with no supply or loss.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
