"""Compare mitochondrial cardiolipin classes after supplying PG 34:1.

Resolve 16:0/18:1 to 18:0/18:1 as one possible acyl exchange. The four
chain product retains one PG plus one CDP-DAG lipid moiety, releasing
CMP to mitochondrial nucleotide exchange. No PG species is presumed
unusable. Follow the fraction of products derived from PG 36:1 only
when some product exists.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_slc25a36 import cmp_m
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l06_scd5 import stearoyl
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PgChainExchange(Component):
    source = (
        "Q96JX3 row 617711 IMP PMID 22683713, PMC11919462 MAM remodeling. "
        "Count SERAC1-dependent machinery including an implicit acyltransferase. "
        "Assume cytosolic donor access and rapid intermembrane PG exchange. "
        "No direct dual catalytic role assigned. Pool hydrolysis and reacylation "
        "at 1/T at unit inputs as in SCD5. Share stearoyl-CoA with SCD5 "
        "at twice unit demand. PG is shared across five unit demands: "
        "this exchange, direct cardiolipin formation below, tafazzin "
        "transacylation (l03_tafazzin) and the two PNPLA8 branches "
        "(l05_pnpla8_pg, l05_pnpla8_pg_sn1). It was sized for the "
        "first two."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    remodeled: Stock = reads_amount(U)
    fatty: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    pg_limit = parameter(5 / T, nonnegative=True)
    donor_limit = parameter(2 / T, nonnegative=True)
    pg_access = share(substrate, capacity=pg_limit * substrate, grant=proportional)
    donor_access = share(donor, capacity=donor_limit * donor, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    replace_chain = cycle(
        rate=activity * enzyme * substrate * donor,
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, remodeled), form(1, fatty), form(1, coa)],
    )


class CardiolipinFormation(Component):
    source = (
        "CRLS1 EC 2.7.8.41. Neutral comparison with equal rates for "
        "the two precursor classes. Assume 1 T conversion at unit enzyme "
        "and donor, matching remodeling. CDP-DAG chains unresolved."
    )
    enzyme: Stock = reads_amount(U)
    pg34: Stock = reads_amount(U)
    pg36: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=limit * donor, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    direct = cycle(rate=activity * enzyme * donor * pg34,
                   per_cycle=[spend(1, donor), spend(1, pg34), form(1, first), form(1, cmp)])
    remodeled = cycle(rate=activity * enzyme * donor * pg36,
                      per_cycle=[spend(1, donor), spend(1, pg36), form(1, second), form(1, cmp)])


serac1 = cell.stock(cytosol, "mam_serac1_machinery", U)
crls1 = cell.stock(matrix, "active_crls1", U)
pg34 = cell.stock(matrix, "pg_34_1", U)
pg36 = cell.stock(matrix, "pg_36_1", U)
donor = cell.stock(matrix, "cdp_dag", U)
first = cell.stock(matrix, "cardiolipin_from_pg34_1", U)
second = cell.stock(matrix, "cardiolipin_from_pg36_1", U)
exchange = PgChainExchange(enzyme=serac1, substrate=pg34, donor=stearoyl,
                           remodeled=pg36, fatty=palmitate, coa=coa)
assembly = CardiolipinFormation(enzyme=crls1, pg34=pg34, pg36=pg36, donor=donor,
                                cmp=cmp_m, first=first, second=second)
parts: tuple[Component, ...] = (
    exchange, assembly,
    *(rule for catalyst in (serac1, crls1) for rule in (
        synthesis(catalyst, 0.05 * U / T, source="Assume active supply balancing 1 U."),
        degradation(catalyst, 0.05 / T, source="Assume slow retirement over 20 T."),
    )),
)
start: dict[Stock, Quantity] = {
    serac1: 1 * U, crls1: 1 * U, pg34: 0 * U, pg36: 0 * U, donor: 1 * U, first: 0 * U, second: 0 * U,
}
