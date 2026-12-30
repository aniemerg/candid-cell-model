"""P00492 rows 97422 and 97468 (IDA), RHEA:25424 in salvage direction.

UniProt P00492 catalytic activity supports guanine plus Mg-associated
PRPP to GMP plus diphosphate. Follow the guanine released during
l06_queuine exchange and assume rapid nucleocytosolic PRPP equilibration
with l12_nampt. GMP reaches GUK1 and competes for GMPR1, without
assuming that every salvaged base becomes GTP for translation.
"""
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
supply = synthesis(active, 0.05 * U / T, source="Effective supply balances loss at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow 20 T lifetime from GUK1.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}


# HPRT1 (UniProt P00492, RHEA:17973) supplies the cytosol pool read by GuanineSalvage.
# Assume effective cytosolic competence at chain release. Direct one chain to the free pool
# before assembly of 4 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "HPRT1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
