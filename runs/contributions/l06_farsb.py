"""Vary FARSB at fixed FARSA. Follow charging of both available
Phe tRNA forms and substrate remaining for PAH. Count a pair once
and each added active tetramer twice in each subunit balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_phe_rs import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PheTetramer(Component):
    source = (
        "CPX-2208 and PMID 20223217 support two FARSA and two FARSB "
        "per active human cytosolic complex. Assume pairing before "
        "tetramerization over a closed subunit pulse. Borrow TRMT6 "
        "1 T pairing and 1/T fractional pair consumption at unit stocks. "
        "Retain basal assembly and tetramer turnover in l06_phe_rs. "
        "Hepatocyte bulk half-lives do not resolve free subunit loss."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter(0.5 / (U * T), nonnegative=True)
    join = cycle(rate=association * alpha * beta,
                 per_cycle=[move(1, alpha, paired), spend(1, beta)])
    finish = cycle(rate=assembly * paired * paired,
                   per_cycle=[spend(2, paired), form(1, tetramer)], publish_extent=True)


alpha, beta, paired = (
    cell.stock(cytosol, name, U) for name in ("free_farsa", "free_farsb", "farsa_farsb_pair")
)
assembly = PheTetramer(alpha=alpha, beta=beta, paired=paired, tetramer=active)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {alpha: 0 * U, beta: 0 * U, paired: 0 * U}
