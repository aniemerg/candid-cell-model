"""R-HSA-9824888. PMID 38287189 supports localized recruitment and
TBK1 activation. Use only for a supplied K63-linked patch cohort
already apposed to a forming autophagosome. Linkage of the generic
Parkin output is unresolved, so OPTN input defaults off. Compare
p62 capture with equal tagged input and finite OPTN:TBK1 supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_sqstm1 import patch
from runs.contributions.l03_tbk1 import loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class OptnRecruitment(Component):
    source = (
        "Assume one OPTN and one TBK1 site per patch as in l03_tbk1. "
        "Assume pairing precedes engagement. Borrow unit-input 1 T "
        "association and assume 2 T residence before dissociation at "
        "each stage. Allow release only before Ser172 phosphorylation."
    )
    receptor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=association * receptor * kinase,
                     per_cycle=[spend(1, receptor), spend(1, kinase), form(1, pair)])
    dissociate = cycle(rate=escape * pair,
                       per_cycle=[spend(1, pair), form(1, receptor), form(1, kinase)])
    bind = cycle(rate=association * pair * cargo,
                 per_cycle=[spend(1, pair), spend(1, cargo), form(1, contact)],
                 publish_extent=True)
    detach = cycle(rate=escape * contact,
                   per_cycle=[spend(1, contact), form(1, cargo), form(1, pair)])


optn = cell.stock(cytosol, "available_optn", U)
tbk1 = cell.stock(cytosol, "available_unphosphorylated_tbk1", U)
pair = cell.stock(cytosol, "optn_tbk1", U)
parts: tuple[Component, ...] = (
    OptnRecruitment(receptor=optn, kinase=tbk1, pair=pair, cargo=patch, contact=loaded),
    *(Access(pool=pool).named(name + "_access") for name, pool in (
        ("free_optn", optn), ("free_tbk1", tbk1), ("optn_tbk1_pair", pair),
        ("polyub_mito_patch", patch), ("optn_tbk1_patch", loaded))),
    *(synthesis(s, 0 * U / T, source="Optional K63 contact pulse.") for s in (optn, tbk1)),
    *(degradation(s, 0.05 / T, source="Assume free lifetime 20 T versus 2 T bound residence.")
      for s in (optn, tbk1)),
)
# Count pair plus all OPTN-contact fates once in each partner balance.
start: dict[Stock, Quantity] = {optn: 0 * U, tbk1: 0 * U, pair: 0 * U}
