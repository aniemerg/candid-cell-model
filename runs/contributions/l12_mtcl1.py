"""Q9Y4B5, PMID 25366663. MTCL1 recruitment via CLASPs and
AKAP450 supports Golgi microtubule stabilization. Select CLASP2
and use the ring-free fraction of GM130:AKAP450. Compare cortical
CLASP2 availability and gamma-ring capture at equal MTCL1 but
different polymer inputs. Each complex holds one scaffold, CLASP2
and MTCL1 crosslinker unit. The bridge additionally masks two
lattice dimers, both restored as polymer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_clasp2 import free as clasp
from runs.contributions.l02_akap9 import docked, polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiBundle(Component):
    source = (
        "Assume cooperative recruitment at 1/T for unit inputs "
        "and 2 T residence as for AKAP450. Use a single effective "
        "crosslink between distinct microtubules, with IPP-like "
        "0.6/(U² T) association and 4 T mean protection. Assume "
        "stabilization and ring recruitment occupy different stages."
    )
    factor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    clasp: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    recruit = parameter(1 / (U * U * T), nonnegative=True)
    leave = parameter(0.5 / T, nonnegative=True)
    cross = parameter(0.6 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    dock = cycle(rate=recruit * factor * scaffold * clasp,
                 per_cycle=[move(1, factor, local), spend(1, scaffold), spend(1, clasp)])
    detach = cycle(rate=leave * local,
                   per_cycle=[move(1, local, factor), form(1, scaffold), form(1, clasp)])
    bundle = cycle(rate=cross * local * lattice * lattice,
                   per_cycle=[move(1, local, bridge), spend(2, lattice)], publish_extent=True)
    release = cycle(rate=off * bridge, per_cycle=[move(1, bridge, local), form(2, lattice)])


free, local, bridge = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("available_mtcl1", "golgi_akap450_clasp2_mtcl1", "golgi_mtcl1_crosslink")
)
parts: tuple[Component, ...] = (
    GolgiBundle(factor=free, scaffold=docked, clasp=clasp, local=local, lattice=polymer, bridge=bridge),
    Access(pool=free).named("mtcl1_access"),
    Access(pool=local).named("golgi_mtcl1_access"),
    synthesis(free, 0 * U / T, source="Optional crosslinker supply. Liver totals do not set local units."),
    degradation(free, 0.05 / T, source="Assumed unbound lifetime five bridge residences."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# MTCL1 (UniProt Q9Y4B5, GO:0008017) supplies the cytosol pool read by GolgiBundle.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "MTCL1", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
