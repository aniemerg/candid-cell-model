"""An extra 30S cohort has already separated from the large RNA.
Vary RPS15A and follow RPS19 consumption and 5' ETS disposal. One 18S
coding set and one RPS15A persist per product, no second LSU release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_zcchc7 import spacer
from runs.contributions.l05_processome import available
from runs.contributions.l05_rrp1 import waiting
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class SiteOne(Component):
    source = (
        "P62244, Reactome R-HSA-6791221 and R-HSA-6791191, PMID 20819938. "
        "Assume RPS15A incorporated before site 1 cleavage on this route. "
        "Use available SSU processome sets as the active machinery including "
        "UTP24, rapid reuse and negligible residence. Count one residual "
        "5' ETS equivalent. Assume 1 T loading at unit input and 1 T "
        "cleavage at the starting 0.25 U processome supply."
    )
    substrate: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    processome: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(4 / (U * T), nonnegative=True)
    capture = cycle(rate=loading * protein * substrate,
                    per_cycle=[move(1, substrate, loaded), spend(1, protein)])
    cleave = cycle(rate=processing * loaded * processome,
                   per_cycle=[move(1, loaded, product), form(1, removed)], publish_extent=True)


protein, substrate, loaded = (
    cell.stock(nucleus, name, U) for name in ("free_rps15a", "pre_rrna_30s", "rps15a_30s")
)
route = SiteOne(substrate=substrate, protein=protein, loaded=loaded, processome=available,
                product=waiting, removed=spacer)
parts: tuple[Component, ...] = (
    route, Access(pool=protein).named("rps15a_access"),
    synthesis(protein, 0 * U / T, source="Optional nuclear delivery."),
    degradation(protein, 0.1 / T, source="Free lifetime 10 T as for RPL15, no hours mapping."),
)
start: dict[Stock, Quantity] = {protein: 0 * U, substrate: 0 * U, loaded: 0 * U}
