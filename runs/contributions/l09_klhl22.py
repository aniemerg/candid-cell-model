"""Q53GT1. PMID 23455478 links KLHL22 to nondegradative PLK1
Lys492 ubiquitination. PMID 26323689 supports USP16 reversal.
Use the post-envelope-breakdown pool of mobile PLK1. Compare
gravin capture at fixed kinase and varying USP16. Include held
and released forms in PLK1 and released in ubiquitin totals.
Omit the disputed DEPDC5 degradation route (doi:10.1038/s41586-024-07974-0).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gravin import free
from runs.contributions.l09_spop import Assembly, core_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2, ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PLK1Release(Component):
    source = (
        "Use one prephosphorylated kinetochore site per PLK1. "
        "Borrow 1 T unit capture and 2 T escape. Assume UBE2D "
        "as donor at generic CRL rate. Assume blocked PBD-dependent "
        "interactions until USP16 reset at unit-input 1/T. Marked "
        "kinase is retained. Water buffered."
    )
    kinase: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    dub: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * kinase * site,
                 per_cycle=[move(1, kinase, held), spend(1, site)])
    detach = cycle(rate=off * held,
                   per_cycle=[move(1, held, kinase), form(1, site)])
    evict = cycle(rate=transfer * held * ligase * donor,
                  per_cycle=[move(1, held, released), move(1, donor, discharged), form(1, site)],
                  publish_extent=True)
    reset = cycle(rate=hydrolysis * dub * released,
                  per_cycle=[move(1, released, kinase), form(1, ub)])


adaptor, ligase, site, held, released, dub = (
    cell.stock(cytosol, name, U) for name in (
        "available_klhl22_sets", "assembled_crl3_klhl22", "plk1_kinetochore_phosphosites",
        "kinetochore_plk1", "released_plk1_k492ub", "active_mitotic_usp16",
    )
)
parts: tuple[Component, ...] = (
    Assembly(core=core_c, adaptor=adaptor, active=ligase).named("assemble_klhl22"),
    Access(pool=held).named("kinetochore_plk1_access"),
    PLK1Release(kinase=free, site=site, held=held, ligase=ligase, donor=charged,
                discharged=e2, released=released, dub=dub, ub=ubiquitin),
    *(synthesis(p, 0 * U / T, source="Optional mitotic cohort.") for p in (adaptor, dub)),
    *(degradation(p, 0.1 / T, source="Borrow free PLK1 lifetime.") for p in (ligase, dub)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, ligase, site, held, released, dub)}
