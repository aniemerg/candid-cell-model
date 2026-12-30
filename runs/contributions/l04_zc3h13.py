"""Human writer cryo-EM, doi:10.1038/s41422-022-00725-8. Resolve
one ZC3H13 docking on VIRMA in the nuclear scaffold. Pool completion
with METTL3:METTL14 recruitment. Follow only full-complex activity on
the l04_wmm cohort. Partial writers may act elsewhere. HAKAI bundled
in the nuclear scaffold excludes junctional CBLL1 from l09_cbll1.
At matched scaffold supply vary ZC3H13 for methylated template output
and nuclear SAH production. Count either constituent free and in WMM.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l04_wmm import wmm
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class WriterCompletion(Component):
    source = (
        "Assume 0.5/(U T) assembly to replace the former 0.1 U/T "
        "supply at 0.5 U scaffold and 0.4 U ZC3H13. No disassembly."
    )
    factor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    finish = cycle(rate=association * factor * scaffold,
                   per_cycle=[move(1, scaffold, active), spend(1, factor)], publish_extent=True)


scaffold = cell.stock(nucleus, "hakai_wtap_virma", U)
factor = cell.stock(nucleus, "free_zc3h13", U)
parts: tuple[Component, ...] = (
    WriterCompletion(factor=factor, scaffold=scaffold, active=wmm),
    Access(pool=factor).named("zc3h13_access"),
    Access(pool=scaffold).named("virma_scaffold_access"),
    synthesis(factor, 0.14 * U / T, source="Balance initial assembly and free factor loss."),
    synthesis(scaffold, 0.15 * U / T, source="Balance assembly and free scaffold turnover."),
    degradation(factor, 0.1 / T, source="Borrow WMM lifetime of 10 T."),
    degradation(scaffold, 0.1 / T, source="Borrow WMM lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {scaffold: 0.5 * U, factor: 0.4 * U}


# ZC3H13 (UniProt Q5T200, GO:0016607) supplies the nucleus pool read by WriterCompletion.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ZC3H13", factor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
