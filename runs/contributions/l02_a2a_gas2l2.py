"""GAS2L2 (Q8NHY3) holds inactive G alpha olf (P38405) for the A2A
adenosine receptor.

PMID 23994616 (Wu 2013; pull-down, co-immunoprecipitation and FRET
in cultured cells): GAS2L2 binds the long cytoplasmic tail of the
A2A receptor and the inactive form of G alpha s, and raising GAS2L2
raises A2A-evoked cAMP in a manner that needs the receptor tail.
The authors propose that it brings the G protein next to the
receptor. The UniProt record lists the same interaction for GNAL,
the striatal stimulatory alpha subunit. Transfer from G alpha s to
G alpha olf is an assumption. No affinity or rate.

Consequence. A supplied surface A2A receptor is occupied by the
shared extracellular adenosine of l09_ada2 and exchanges GTP onto
the Golf-GDP of l01_adcy5, the pool the dopamine D1 receptor uses.
Free GAS2L2 of l01_gas2l2 docks Golf-GDP. An occupied receptor
activates docked Golf faster than free Golf and releases GAS2L2,
which binds only the inactive form. Golf-GTP drives the existing
ADCY5 and cAMP and is reset by the existing GTPase step. Other
routes changed: GAS2L2 held on Golf is not available for stress
fiber docking and EB1 guidance, and adenosine competes with
dopamine for one Golf pool. Compare cAMP, Golf-GTP and actin-docked
GAS2L2 at matched adenosine as GAS2L2 varies.

Assumed: every occupied receptor is active, docked Golf is not
available to D1 until released, a twofold assisted exchange, and
all rates. Beta-gamma is lumped as in l01_adcy5. Supply is zero by
default. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_adcy5 import activated, resting
from runs.contributions.l01_gas2l2 import free as gas2l2
from runs.contributions.l09_ada2 import adenosine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class A2aGolfCoupling(Component):
    source = (
        "PMID 23994616. Assumed scales: adenosine capture 1/(U T) "
        "with 2 T residence as for ADORA1, direct exchange 1/(U2 T) "
        "as for D1 in l01_adcy5, GAS2L2 docking 1/(U T) with 2 T "
        "residence, and assisted exchange 2/(U2 T). One adenosine per "
        "receptor, one Golf per GAS2L2, one GTP per activation. The "
        "occupied receptor and GAS2L2 are retained."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    undocking = parameter(0.5 / T, nonnegative=True)
    assisted = parameter(2 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * receptor * ligand,
                 per_cycle=[move(1, receptor, occupied), spend(1, ligand)])
    leave = cycle(rate=escape * occupied,
                  per_cycle=[move(1, occupied, receptor), form(1, ligand)])
    load = cycle(rate=exchange * occupied * resting * donor,
                 per_cycle=[move(1, resting, activated), move(1, donor, displaced)],
                 publish_extent=True)
    dock = cycle(rate=docking * scaffold * resting,
                 per_cycle=[move(1, resting, held), spend(1, scaffold)])
    undock = cycle(rate=undocking * held,
                   per_cycle=[move(1, held, resting), form(1, scaffold)])
    present = cycle(rate=assisted * occupied * held * donor,
                    per_cycle=[move(1, held, activated), form(1, scaffold),
                               move(1, donor, displaced)], publish_extent=True)


surface, occupied, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_adora2a", "adenosine_adora2a", "gas2l2_golf_gdp",
))
parts: tuple[Component, ...] = (
    synthesis(surface, 0 * U / T, source="Optional striatal A2A receptor cohort."),
    degradation(surface, 0.1 / T, source="Borrow the 10 T surface lifetime used for ADORA1."),
    Access(pool=surface).named("l02b_surface_adora2a_access"),
    Access(pool=held).named("l02b_gas2l2_golf_gdp_access"),
    A2aGolfCoupling(receptor=surface, ligand=adenosine, occupied=occupied, resting=resting,
                    activated=activated, scaffold=gas2l2, held=held, donor=gtp,
                    displaced=gdp).named("l02b_a2a_gas2l2_golf_coupling"),
)
# Occupied counts one receptor and one adenosine. Held counts one
# GAS2L2 and one Golf-GDP. Golf total: resting + held + activated.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
