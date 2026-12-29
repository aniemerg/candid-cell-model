"""Follow free vitamin B6 through hydrolysis and ATP-dependent return.

R03 Q8TCD6 row 566281 EXP, PMID 16054448 and RHEA:20533 support
PLP hydrolysis. UniProt Q8TCD6 lists 633 nmol/min/mg on PLP. Use the
substrate preference only. Specific activity per protein mass cannot
calibrate this shared clock. PDXK EC 2.7.1.35 rephosphorylates pyridoxal.
Ignore minor PHOSPHO2 substrates and assume enzyme-bound PLP is protected.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_pnpo import plp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class B6Exchange(Component):
    source = (
        "Assume cytosolic, metal-competent enzyme pools, excess water "
        "and unsaturated rates giving 1 U/T at unit inputs, comparable "
        "to l02_pnpo. One full turn spends ATP and liberates phosphate."
    )
    phosphatase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    pyridoxal: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    phosphorylation = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(rate=hydrolysis * phosphatase * cofactor,
                    per_cycle=[spend(1, cofactor), form(1, pyridoxal), form(1, phosphate)],
                    publish_extent=True)
    restore = cycle(rate=phosphorylation * kinase * pyridoxal * atp,
                    per_cycle=[spend(1, pyridoxal), spend(1, atp), form(1, cofactor), form(1, adp)],
                    publish_extent=True)


enzyme = cell.stock(cytosol, "active_phospho2", U)
kinase = cell.stock(cytosol, "active_pdxk", U)
pyridoxal = cell.stock(cytosol, "pyridoxal", U)
exchange = B6Exchange(phosphatase=enzyme, kinase=kinase, cofactor=plp, pyridoxal=pyridoxal,
                      phosphate=phosphate_c, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    exchange, Access(pool=plp).named("free_plp_access"),
    *(synthesis(s, 0.1 * U / T, source="Assume steady supply at 1 U.") for s in (enzyme, kinase)),
    *(degradation(s, 0.1 / T, source="Borrow 10 T PNPO lifetime.") for s in (enzyme, kinase)),
)
# Supply PMP as in l02_pnpo. Add pyridoxal to PMP + PLP + holo ALT1
# when comparing alanine transfer at different hydrolysis rates.
start: dict[Stock, Quantity] = {enzyme: 1 * U, kinase: 1 * U, pyridoxal: 0 * U}
