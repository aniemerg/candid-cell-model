"""PMID 32427860, human 293T association and tRNA modification assays.
Resolve METTL2A only and one DALRD3 targeting unit per active writer.
Use a cytosolic, otherwise mature tRNA-Arg CCU/UCU subset. Assume
rapid SAM and SAH exchange with nucleus, no isoacceptor distinction
after first release to RARS1. Unmodified RNA can bypass capture.

Replace equal starting free Arg tRNA with eligible RNA. Compare
arginine left for ARG1 or charged RNA delivered to ATE1 at fixed
donor input. Count RNA in bound as well as free and charged states,
each partner in writer and bound, one SAH per methylated release.
Borrow 1 T unit encounters and 1 T chemistry at 4 U SAM from NSUN2,
2 T partner residence, 1 T bypass. All rates illustrative."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, move
from runs.contributions.l06_arg1 import free
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import synthesis, degradation


class ArginineWriter(Component):
    source = __doc__
    catalytic: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.25 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    join = cycle(rate=association * catalytic * adapter,
                 per_cycle=[move(1, catalytic, writer), spend(1, adapter)])
    separate = cycle(rate=off * writer,
                     per_cycle=[move(1, writer, catalytic), form(1, adapter)])
    capture = cycle(rate=association * writer * eligible,
                    per_cycle=[move(1, eligible, bound), spend(1, writer)])
    methylate = cycle(rate=transfer * bound * sam,
                      per_cycle=[move(1, bound, free), move(1, sam, sah), form(1, writer)],
                      publish_extent=True)
    bypass = flow(source=eligible, target=free, rate=escape * eligible, publish_total=True)


catalytic = cell.stock(cytosol, "free_mettl2a", U)
adapter = cell.stock(cytosol, "free_dalrd3", U)
writer = cell.stock(cytosol, "dalrd3_mettl2a", U)
eligible = cell.stock(cytosol, "arg_trna_c32_eligible", U)
bound = cell.stock(cytosol, "dalrd3_mettl2a_arg_trna", U)
reaction = ArginineWriter(
    catalytic=catalytic,
    adapter=adapter,
    writer=writer,
    eligible=eligible,
    bound=bound,
    free=free,
    sam=sam,
    sah=sah,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=writer).named("mettl2a_writer_access"),
    Access(pool=eligible).named("arg_c32_access"),
    *(part for name, stock in (("dalrd3", adapter), ("mettl2a", catalytic)) for part in (
        Access(pool=stock).named(name + "_free_access"),
        synthesis(stock, 0 * U / T, source="Optional cytosolic partner pulse."),
        degradation(stock, 0.1 / T, source="Borrow NSUN2 lifetime for free partner."),
    )),
)
start: dict[Stock, Quantity] = {
    catalytic: 0 * U,
    adapter: 0 * U,
    writer: 0 * U,
    eligible: 0 * U,
    bound: 0 * U,
}


# METTL2A (UniProt Q96IZ6, RHEA:50960) supplies the cytosol pool read by ArginineWriter.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "METTL2A", catalytic, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# DALRD3 (UniProt Q5D0E6, GO:0004812) supplies the cytosol pool read by ArginineWriter.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_dalrd3 = expression_sources.replace_supply(
    parts, "DALRD3", adapter, route="rapid", existing_message=True,
)
parts = expression_birth_dalrd3.parts
start.update(expression_birth_dalrd3.start)
