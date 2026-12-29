"""R-HSA-1592240 PMID 7799916. Resolve nuclear respiratory factor
2 (GABP) with a single long beta partner type. Treat the event's
beta and gamma forms as alternatives. Model two alpha:beta dimers
on paired promoter sites. PMC548005 supports human TFB1M promoter
response. Keep NRF1 and coactivation permissive. Follow only the
inducible increment above the existing matrix TFB1M supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_tfb1m import active as tfb1m
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearRespiratoryFactor(Component):
    source = (
        "Assume protected dimers, one T unit encounter and residence "
        "times. Lump transcription, processing and export at one "
        "cytosolic message per occupied promoter per T. Assume "
        "permissive polymerase and nucleotide supply for this pulse. "
        "Pool import and maturation into a one T residence."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=association * alpha * beta,
                 per_cycle=[spend(1, alpha), spend(1, beta), form(1, dimer)], publish_extent=True)
    bind = cycle(rate=binding * dimer * dimer * promoter,
                 per_cycle=[spend(2, dimer), move(1, promoter, occupied)], publish_extent=True)
    reset = cycle(rate=turnover * occupied,
                  per_cycle=[form(2, dimer), move(1, occupied, promoter)], publish_extent=True)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=turnover * occupied, publish_total=True)
    deliver = flow(source=precursor, target=enzyme, rate=turnover * precursor, publish_total=True)


alpha, beta, dimer, promoter, occupied = (
    cell.stock(nucleus, name, U) for name in (
        "gabpa", "gabpb1_long", "gabpa_gabpb1l", "tfb1m_promoter", "tfb1m_gabp_tetramer",
    )
)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "tfb1m_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    NuclearRespiratoryFactor(alpha=alpha, beta=beta, dimer=dimer, promoter=promoter,
                             occupied=occupied, message=message, precursor=precursor, enzyme=tfb1m),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_tfb1m"),
    tr.MessageDecay(message=message, inactive=inactive).named("tfb1m_decay"),
    *(p for subunit, name in ((alpha, "gabpa"), (beta, "gabpb1l")) for p in (
        Access(pool=subunit).named(name + "_access"),
        synthesis(subunit, 0 * U / T, source="Optional nuclear pulse."),
        degradation(subunit, 0.1 / T, source="Assume 10 T free lifetime."),
    )),
)
# Compare 12S helix methylation at fixed alpha and limiting beta.
# Each occupied promoter holds two of each subunit.
start: dict[Stock, Quantity] = {
    alpha: 0 * U, beta: 0 * U, dimer: 0 * U, promoter: 1 * U, occupied: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
