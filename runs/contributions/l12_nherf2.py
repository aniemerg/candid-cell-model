"""Q15599. PMID 11948184 supports calcium-dependent E3KARP
(NHERF2) and alpha-actinin-4 association with NHE3, oligomerization
and uptake. Apply to apical SLC9A3 with permissive local PKC.
Assume a minimal pair of NHE3 and NHERF2 linked by one ACTN4 dimer.
This short pulse starts with intact factors and unmarked exchangers.

Compare Na/H exchange and AP1B-accessible clathrin at matched calcium
with and without NHERF2. Count two transporters and scaffolds and
one actinin dimer per cluster. Return both scaffolds and the dimer
as two cargo units join existing uptake. Calcium is a rapid signal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_mast2 import carrier
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_slc9a3 import loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApicalCluster(Component):
    source = __doc__
    exchanger: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    # Assume paired capture is committed and silences exchange.
    # Use dilute mass action with identical-pair symmetry and the
    # common 1 U calcium half-response. At 1 U coat use the existing
    # NHE3 0.5/T capture scale and one coat equivalent per exchanger.
    assemble = parameter(1 / (U * U * U * U * T), nonnegative=True)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    engage = cycle(rate=assemble * exchanger * exchanger * adaptor * adaptor * linker
                   * ca / (1 * U + ca) / 2,
                   per_cycle=[spend(2, exchanger), spend(2, adaptor), spend(1, linker), form(1, cluster)])
    sort = cycle(rate=capture * cluster * coat, publish_extent=True,
                 per_cycle=[spend(1, cluster), spend(2, coat), form(2, loaded),
                            form(2, adaptor), form(1, linker)])


adaptor = cell.stock(cytosol, "apical_nherf2", U)
linker = cell.stock(cytosol, "apical_actn4_dimer", U)
cluster = cell.stock(cytosol, "paired_nhe3_nherf2_actn4", U)
parts: tuple[Component, ...] = (
    ApicalCluster(exchanger=carrier, adaptor=adaptor, linker=linker, ca=calcium,
                  cluster=cluster, coat=lattice, loaded=loaded),
    # Apical NHERF2 is also held by occupied LPAR2 in l06_lpar2. Its one
    # policy sits here with its owner.
    Access(pool=adaptor).named("apical_nherf2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, linker, cluster)}
