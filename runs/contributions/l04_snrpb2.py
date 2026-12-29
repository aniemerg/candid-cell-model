"""Human U2 architecture doi:10.1038/s41467-023-36489-x.
Track one SNRPB2 (U2-B'') and one SNRPA1 (U2-A') per nuclear
12S particle. Use optional Sm-loaded U2 lacking these proteins.
PMID 10385517, HeLa nuclear fractions, supports SF3b addition
before the SF3A2-bearing trimer. Model the fraction capturing
free SF3b with helicase assistance buffered. The existing DDX42
route competes for the same 12S and SF3b. No direct binary
SNRPB2:SF3A2 interaction assumed. Vary SNRPB2 for 15S delivery
and available U2 at matched RNA and helicases. Retain both
subunits through 17S formation and subsequent U2 use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_ddx42 as shared, l04_sf3a as late
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class U2CoreProgression(Component):
    source = "Borrow 1 T assembly steps at unit partner input from SF3a. Pool A' and B'' recruitment."
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    sf3b: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=capture * a * b * rna,
                     per_cycle=[move(1, rna, core), spend(1, a), spend(1, b)])
    advance = cycle(rate=association * core * sf3b,
                    per_cycle=[move(1, core, precursor), spend(1, sf3b)], publish_extent=True)


a, b, rna = (
    cell.stock(nucleus, key, U) for key in ("free_snrpa1", "free_snrpb2", "u2_sm_without_a_b")
)
parts: tuple[Component, ...] = (
    Access(pool=shared.core).named("u2_12s_access"),
    Access(pool=shared.sf3b).named("u2_sf3b_access"),
    U2CoreProgression(a=a, b=b, rna=rna, core=shared.core, sf3b=shared.sf3b, precursor=late.precursor),
)
start: dict[Stock, Quantity] = {a: 0 * U, b: 0 * U, rna: 0 * U}
