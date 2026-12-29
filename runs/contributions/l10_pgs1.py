"""R-HSA-1482939. PGS1 commits CDP-DAG to phosphatidylglycerophosphate.

At fixed TAMM41 output compare CRLS1 cardiolipin formation with and
without active PGS1. Both draw on the one inner membrane CDP-DAG pool
of l01_serac1, so a cardiolipin made from new PG costs two CDP-DAG:
one here and one at CRLS1. Each turn also takes one glycerol 3-phosphate
from the pool shared with GPD1, GPD2 and PGP phosphatase, and releases
one matrix CMP for SLC25A36. PGP now has its consumer: PTPMT1
dephosphorylates it to PG in l05_ptpmt1 (R-HSA-1483197), so this
enzyme is switched on at the 1 U and 0.05 U/T this file asked for,
and the de novo route to PG runs. Set the supply and start back to
zero to recover the earlier optional cohort. Implemented and
parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l01_serac1 import donor
from runs.contributions.l03_slc25a36 import cmp_m
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycerophosphateTransfer(Component):
    source = (
        "Reactome R-HSA-1482939, Q32NB8, EC 2.7.8.5: CDP-diacylglycerol "
        "+ sn-glycerol 3-phosphate = phosphatidylglycerophosphate + CMP. "
        "Kawasaki et al. 1999 J Biol Chem 274:1828 cloned the CHO enzyme "
        "that restores PGP synthase activity and PG and cardiolipin in a "
        "deficient mutant. No human kinetic constants are used. "
        "Borrowed: the dilute 1/(U² T) scale of CRLS1 in l01_serac1, so "
        "the two CDP-DAG users compare at equal unit rates. "
        "Assumed: an inner membrane site reached by cytosolic glycerol "
        "3-phosphate without a modeled carrier, low occupancy by both "
        "substrates, buffered protons and no reverse reaction. CDP-DAG "
        "chains stay unresolved, as in l03_crls1."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * donor * acceptor,
        per_cycle=[spend(1, donor), spend(1, acceptor), form(1, product), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_pgs1", U)
pgp = cell.stock(matrix, "phosphatidylglycerophosphate", U)
route = GlycerophosphateTransfer(
    enzyme=active, donor=donor, acceptor=glycerol3p, product=pgp, released=cmp_m,
).named("l10_pgs1_glycerophosphate_transfer")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pgp).named("l10_pgp_access"),
    synthesis(active, 0.05 * U / T, source="Balanced at 1 U now that PTPMT1 drains PGP. Lumps import and membrane insertion."),
    degradation(active, 0.05 / T, source="Borrow the CRLS1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, pgp: 0 * U}
