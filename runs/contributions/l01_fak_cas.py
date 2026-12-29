"""Direct Cas docking to active FAK/Src before CRK recruitment.

PMID 7479864 supports Cas SH3 recognition of FAK. PMID 8649368
connects integrin adhesion and Src-dependent Cas phosphorylation.
Resolve this contact separately from the BCAR3 and endothelin paths,
using IPP as a local adhesion proxy as in l02_cas. Assume the free
dephosphorylated cohort is accessible without prebound BCAR3.

Compare paxillin marking and SH2D3C assembly at matched free kinase
and variable IPP. Each docked state retains one kinase set and one
BCAR1, with one ATP phosphate passed to the common PTPN12 substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cas import bridged, cas
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ptpn12 import bare
from runs.contributions.l12_met_pxn import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DirectCas(Component):
    source = (
        "Borrow BCAR3 1 U local half-effect and 2 T residence. "
        "Assume 1/(U T) capture and 1/T catalytic turnover at "
        "unit ATP, releasing mobile phospho-Cas immediately."
    )
    kinase: Stock = reads_amount(U)
    contacts: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * kinase * free * contacts / (1 * U + contacts),
                 per_cycle=[move(1, free, held), spend(1, kinase)])
    leave = cycle(rate=off * held, per_cycle=[move(1, held, free), form(1, kinase)])
    mark = cycle(rate=transfer * held * atp,
                 per_cycle=[move(1, held, product), form(1, kinase), move(1, atp, adp)],
                 publish_extent=True)


held = cell.stock(cytosol, "fak_src_docked_bcar1", U)
parts: tuple[Component, ...] = (
    DirectCas(kinase=enzyme, contacts=bridged, free=bare, held=held, product=cas,
              atp=atp_c, adp=adp_c),
    Access(pool=held).named("fak_src_bcar1_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
