"""P00492 rows 97422 and 97468 (IDA), RHEA:25424 in salvage direction.

UniProt P00492 catalytic activity supports guanine plus Mg-associated
PRPP to GMP plus diphosphate. Follow the guanine released during
l06_queuine exchange and assume rapid nucleocytosolic PRPP equilibration
with l12_nampt. GMP reaches GUK1 and competes for GMPR1, without
assuming that every salvaged base becomes GTP for translation.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l06_queuine import guanine
from runs.contributions.l12_nampt import prpp
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_dtd1 import ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GuanineSalvage(Component):
    source = (
        "Assume permissive magnesium and low substrate encounters at "
        "1 U/T for unit reactants. Allow two such requests for PRPP "
        "before proportional allocation. Omit hypoxanthine competition."
    )
    active: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    limit = parameter(2 * U / T, nonnegative=True)
    access = share(donor, capacity=limit, grant=proportional)
    efficiency = parameter(1 / (U * U * T), nonnegative=True)
    salvage = cycle(rate=efficiency * active * base * donor,
                    per_cycle=[spend(1, base), spend(1, donor), form(1, product), form(1, released)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_hprt1", U)
route = GuanineSalvage(active=active, base=guanine, donor=prpp, product=gmp, released=ppi)
# HPRT1 forms a 4-chain enzyme. Mature HPRT1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
hprt1_assembly = homomer(
    "HPRT1", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P00492 (HPRT1), RHEA:17973. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(hprt1_assembly.chain, 0.05 * U / T, source="Effective supply balances loss at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow 20 T lifetime from GUK1.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}


# HPRT1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "HPRT1", hprt1_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *hprt1_assembly.parts)
start.update(hprt1_assembly.start)
