"""Resolve transient PACSIN1 capture of the neuronal 4R tau cohort.

Q9BY11. PMC3501072 reports PACSIN1–tau association in mouse tissue
and reduced tau-dependent microtubule stabilization in cultured cells.
Test lower effective lattice access by partitioning soluble tau before
recruitment. Assume exclusion from the lattice while paired as a
limiting case. Leave the independent 3R cohort unchanged without
inferring isoform selectivity.

Compare MAP7D2 capture and 4R phosphorylation under equal transcript
input at varied PACSIN1. Count the pair once toward unmarked tau and
the PACSIN1 pool. No polymer or additional lattice inventory created.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_mark1 import tau
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TauPartition(Component):
    source = (
        "Assume one accessible PACSIN1 SH3 site per mobile tau and "
        "a stable adapter pool over the observation interval. Borrow "
        "1 T unit association and 2 T residence from 4R lattice binding. "
        "Assume kinase access after dissociation."
    )
    site: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * site * mobile,
                    per_cycle=[move(1, site, paired), spend(1, mobile)])
    release = cycle(rate=off * paired, per_cycle=[move(1, paired, site), form(1, mobile)])


site = cell.stock(cytosol, "pacsin1_sh3_sites", U)
paired = cell.stock(cytosol, "pacsin1_tau4r", U)
parts: tuple[Component, ...] = (
    TauPartition(site=site, mobile=tau, paired=paired),
    # The SH3 site pool gained a second consumer: l01b_cobl_pacsin1
    # captures COBL on the same sites (Schwintzer et al. 2011, syndapin I
    # SH3 binding the COBL proline-rich region). The ceiling is declared
    # once here in the owner's file so both captures share the pool.
    Access(pool=site).named("pacsin1_sh3_site_access"),
)
start: dict[Stock, Quantity] = {site: 0 * U, paired: 0 * U}
