"""Route one large RNA set through uL2 loading to joint pre-60S.

P62917 PMID 23636399 and 32669547 support one RPL8 per particle.
PMID 23103944 identifies NO66-dependent RPL8 histidyl hydroxylation.
Assume nuclear access on a uL2-bearing precursor with other proteins
buffered except eL31 and uL15. Both forms proceed equally to GTPBP4.
For a conditional cohort, vary RPL8 with competing implicit uL2 routes
off. Compare eL31 use and GTPBP4 recruitment. Count one RNA and one
RPL8 through both precursor forms and all joint descendants. Each
mark consumes one oxygen and one 2-oxoglutarate as in RIOX2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l06_gtpbp4 as joint, l06_riox2 as cosub
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Ul2Assembly(Component):
    source = (
        "Borrow the RIOX2 0.5/T unit-input marking scale for iron-loaded "
        "RIOX1, rapid nuclear exchange and joint 1/T unit-input assembly."
    )
    protein: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    el31: Stock = reads_amount(U)
    ul15: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * protein * rna, per_cycle=[move(1, rna, plain), spend(1, protein)])
    mark = cycle(rate=activity * enzyme * plain * oxygen * keto,
                 per_cycle=[move(1, plain, marked), move(1, keto, succinate),
                            spend(1, oxygen), form(1, gas)], publish_extent=True)
    join = cycle(rate=assembly * plain * el31 * ul15,
                 per_cycle=[move(1, plain, complete), spend(1, el31), spend(1, ul15)], publish_extent=True)
    join_marked = cycle(rate=assembly * marked * el31 * ul15,
                        per_cycle=[move(1, marked, complete), spend(1, el31), spend(1, ul15)], publish_extent=True)


protein, plain, enzyme, marked = (cell.stock(nucleus, name, U) for name in (
    "free_nucleolar_rpl8", "ul2_pre60s", "active_riox1", "hydroxy_ul2_pre60s",
))
parts: tuple[Component, ...] = (
    Ul2Assembly(protein=protein, rna=joint.ss.remainder, plain=plain, enzyme=enzyme, oxygen=cosub.oxygen,
                keto=cosub.keto, succinate=cosub.succinate, gas=cosub.gas, marked=marked,
                el31=joint.l05_rpl31.imported, ul15=joint.l06_rpl27a.nuclear, complete=joint.particle),
    Access(pool=protein).named("rpl8_access"),
    *(rule for stock in (protein, enzyme) for rule in (
        synthesis(stock, 0 * U / T, source="Optional nucleolar delivery."),
        degradation(stock, 0.1 / T, source="Borrow RIOX2 lifetime without mapping hepatocyte hours."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (protein, plain, enzyme, marked)}


# RIOX1 (UniProt Q9H6W3, RHEA:42032) supplies the nucleus pool read by Ul2Assembly.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "RIOX1", enzyme, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
