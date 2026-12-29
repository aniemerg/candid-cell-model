"""O43424. PMID 40957579, human GluD2 in lipid bilayers at
37 C responded to D-serine. Restrict the pulse to D-serine given
different glycine results in the in situ study PMID 34936451.
Assume a permissive postsynaptic context. Model the calcium tracer
of RHEA:29671 without inferring its fraction of total current.

Compare PMCA recovery with equal external calcium at different
D-serine inputs. Count calcium across both faces and receptor
tetramers across both states. No conversion of L-serine here.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeltaTwo(Component):
    source = (
        "Preassembled receptors at tracer abundance relative to ligand. "
        "Assume fast activation with 1 U midpoint, desensitization in "
        "1 T of open time and recovery in 4 T. Assume 0.1/T fractional "
        "calcium passage at unit open amount and fixed inward drive."
    )
    ready: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    agonist: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    closing = parameter(1 / T, nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _open = ready * agonist / (agonist + midpoint)
    desensitize = flow(source=ready, target=refractory, rate=closing * _open)
    recover = flow(source=refractory, target=ready, rate=recovery * refractory)
    entry = flow(source=external, target=internal, rate=permeability * _open * external,
                 publish_total=True)


ready = cell.stock(cytosol, "surface_grid2_tetramer", U)
refractory = cell.stock(cytosol, "desensitized_grid2", U)
outside = cell.stock(cytosol, "external_d_serine", U)
route = DeltaTwo(ready=ready, refractory=refractory, agonist=outside,
                 external=bath, internal=calcium)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (route,
    SharedDraw(pool=outside).named("cytosol_external_d_serine_shared_draw"),)
start: dict[Stock, Quantity] = {ready: 0 * U, refractory: 0 * U, outside: 0 * U}
