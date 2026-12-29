"""At fixed partner supply vary NOMO2 against NOMO1 and NOMO3.
Count each assembled set once whether occupied or free, and each
docked ribosome in the common multipass translation balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_bos import targeted
from runs.contributions.l02_nomo3 import NomoThreeDocking, nicalin, tmem
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NomoTwoAssembly(Component):
    source = (
        "Q5JPE7 PMID 36261522 and CPX-8022. Count one functional "
        "allotment each of NOMO2, Nicalin and TMEM147. Zero roster "
        "counts leave copy numbers unresolved. Match l02_nomo3 1 U/T "
        "assembly at unit pools and implicit PAT/GEL. Allow three unit "
        "requests/T for shared partners. Closed assembly pulse."
    )
    nomo: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    scaffolds = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    sites = share(membrane, capacity=ceiling * membrane, grant=proportional)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    form_set = cycle(rate=assembly * nomo * scaffold * membrane,
                     per_cycle=[move(1, nomo, assembled), spend(1, scaffold), spend(1, membrane)],
                     publish_extent=True)


class NomoTwoDocking(NomoThreeDocking):
    source = "CPX-8022. Borrow NOMO3 docking and completion rates, no assumed cargo preference."


two = cell.stock(cytosol, "er_free_nomo2", U)
available = cell.stock(cytosol, "er_ready_bos_8022", U)
docked = cell.stock(cytosol, "er_bos_8022_ribosomes", U)
assembly = NomoTwoAssembly(nomo=two, scaffold=nicalin, membrane=tmem, assembled=available)
routing = NomoTwoDocking(targeted=targeted, available=available, docked=docked, free=free)
parts: tuple[Component, ...] = (assembly, routing)
start: dict[Stock, Quantity] = {two: 0 * U, available: 0 * U, docked: 0 * U}
