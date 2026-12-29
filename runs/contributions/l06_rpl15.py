"""Compare XRN2 access for exposed nuclear fragments at variable RPL15.
Use an optional 36S input in place of corresponding remainder. One LSU
coding set passes through each intermediate. Bound XRN2 returns intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_nol9 import xrn2
from runs.contributions.l05_processome import remainder
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ItsOneTrimming(Component):
    source = (
        "P61313 and PMC6058779 Fig 3B. Human cell data link limited RPL15 "
        "to 36S and 36S-C accumulation and reduced 32.5S. Represent this "
        "dependence by one RPL15 required for productive XRN2 engagement "
        "on the alternative 36S route. Incorporation time assumed, no direct "
        "protein interaction inferred. Pool 36S-C and subsequent finishing "
        "to remainder. Borrow XRN2 1 T unit-input capture and 2 T residence. "
        "Count excised ITS1 regions rather than individual nucleotide products."
    )
    substrate: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    trimming = parameter(0.5 / T, nonnegative=True)
    incorporate = cycle(rate=loading * protein * substrate,
                        per_cycle=[move(1, substrate, competent), spend(1, protein)])
    bind = cycle(rate=binding * competent * enzyme,
                 per_cycle=[move(1, competent, engaged), spend(1, enzyme)])
    process = cycle(rate=trimming * engaged,
                    per_cycle=[move(1, engaged, product), form(1, enzyme), form(1, removed)],
                    publish_extent=True)


substrate, protein, loaded, bound, removed = (
    cell.stock(nucleus, name, U) for name in
    ("pre_rrna_36s", "free_rpl15", "rpl15_36s", "xrn2_rpl15_36s", "xrn2_trimmed_its1_regions")
)
route = ItsOneTrimming(substrate=substrate, protein=protein, competent=loaded, enzyme=xrn2,
                       engaged=bound, product=remainder, removed=removed)
parts: tuple[Component, ...] = (
    route, Access(pool=protein).named("rpl15_access"),
    synthesis(protein, 0 * U / T, source="Optional nuclear supply."),
    degradation(protein, 0.1 / T, source="Borrow 10 T free RPL8 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (substrate, protein, loaded, bound, removed)}
