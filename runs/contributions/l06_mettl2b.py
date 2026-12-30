"""Compare methylated release and RARS1 supply at fixed DALRD3
while varying METTL2B. Count the adaptor in both free writers and
RNA-bound complexes. Leave unmodified bypass to l05_dalrd3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l05_dalrd3 as a
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SecondArgWriter(Component):
    source = (
        "Q5D0E6 PMID 32427860 human 293T METTL2B and DALRD3 "
        "copurification and Arg tRNA modification. Assume equal access "
        "to the METTL2A cohort, one targeting partner per enzyme and "
        "rapid SAM exchange. Borrow 1/(U T) association, 0.5/T release "
        "and 0.25/(U T) transfer. DALRD3 has no charging reaction here."
    )
    protein: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * protein * adapter,
                     per_cycle=[move(1, protein, writer), spend(1, adapter)])
    split = cycle(rate=off * writer, per_cycle=[move(1, writer, protein), form(1, adapter)])
    load = cycle(rate=binding * writer * substrate,
                 per_cycle=[move(1, substrate, complexed), spend(1, writer)])
    modify = cycle(rate=activity * complexed * sam,
                   per_cycle=[move(1, complexed, product), move(1, sam, sah), form(1, writer)],
                   publish_extent=True)


free, writer, bound = (
    cell.stock(cytosol, name, U) for name in ("free_mettl2b", "dalrd3_mettl2b", "dalrd3_mettl2b_arg_trna")
)
parts: tuple[Component, ...] = (
    SecondArgWriter(protein=free, adapter=a.adapter, writer=writer, substrate=a.eligible,
                    complexed=bound, product=a.free, sam=a.sam, sah=a.sah),
    Access(pool=free).named("mettl2b_free_access"),
    Access(pool=writer).named("mettl2b_writer_access"),
    synthesis(free, 0 * U / T, source="Conditional METTL2B input."),
    degradation(free, 0.1 / T, source="Match unassembled METTL2A lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, writer, bound)}


# METTL2B (UniProt Q6P1Q9, RHEA:50960) supplies the cytosol pool read by SecondArgWriter.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "METTL2B", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
