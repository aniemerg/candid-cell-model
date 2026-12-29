"""Nuclear snRNA delivery to two competing SMN clients.

R-HSA-191825 and PMID 11333016 support PHAX on CBC-bound capped
snRNAs. Treat supplied capped U1 and compact U2 precursors as competent
for export. U6 excluded. Assume one CBC and one PHAX per cargo, with
PHAX phosphorylation implicit. Borrow the RanBP2 stripping route from
l08_cby1, returning one XPO1:Ran-GTP to that module for hydrolysis
and receptor recovery. Fold separate CBC and PHAX reimport into release.
Include both cargo states in CBC, PHAX and snRNA totals and each arrived
state in Ran and XPO1 totals. U1 goes directly to SMN, U2 to DDX20.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_smn as smn, l04_ddx20 as opening, l08_cby1 as pore, l09_srrt as cap
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SnRNAExport(Component):
    source = (
        "R-HSA-191825. Assume concerted 1 T cap complex formation at "
        "unit partners. Borrow Chibby transit and stripping rates."
    )
    rna: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    phax: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(
        rate=assembly * rna * cbc * phax,
        per_cycle=[spend(1, rna), spend(1, cbc), spend(1, phax), form(1, bound)],
    )
    transit = cycle(
        rate=pore.route.transit * bound * receptor * ran,
        per_cycle=[move(1, bound, arrived), spend(1, receptor), spend(1, ran)],
    )
    release = cycle(
        rate=pore.route.stripping * ranbp2 * arrived,
        per_cycle=[spend(1, arrived), form(1, stripped), form(1, cbc),
                   form(1, phax), form(1, delivered)], publish_extent=True,
    )


phax = cell.stock(nucleus, "available_phax", U)
u1 = cell.stock(nucleus, "capped_u1_precursor", U)
u2 = cell.stock(nucleus, "capped_compact_u2_precursor", U)
u1_bound = cell.stock(nucleus, "cbc_phax_u1", U)
u2_bound = cell.stock(nucleus, "cbc_phax_u2", U)
u1_arrived = cell.stock(cytosol, "xpo1_ran_cbc_phax_u1", U)
u2_arrived = cell.stock(cytosol, "xpo1_ran_cbc_phax_u2", U)
parts: tuple[Component, ...] = (
    Access(pool=phax).named("phax_access"),
    Access(pool=pore.xpo1).named("xpo1_access"),
    *(SnRNAExport(rna=rna, cbc=cap.free, phax=phax, bound=bound, receptor=pore.xpo1,
                  ran=pore.ran_gtp, arrived=arrived, ranbp2=pore.ranbp2,
                  stripped=pore.stripped, delivered=delivered).named(name)
      for name, rna, bound, arrived, delivered in (
          ("phax_u1", u1, u1_bound, u1_arrived, smn.rna),
          ("phax_u2", u2, u2_bound, u2_arrived, opening.compact),
      )),
)
start: dict[Stock, Quantity] = {
    phax: 1 * U, u1: 0 * U, u2: 0 * U, u1_bound: 0 * U, u2_bound: 0 * U,
    u1_arrived: 0 * U, u2_arrived: 0 * U,
}
