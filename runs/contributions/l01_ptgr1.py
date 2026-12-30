"""Extend l03_hpgd's pulse into 13,14-dihydro-15-keto-PGE2.

HPGD reduces NAD+ to NADH. PTGR1 uses a different shared pool, returning
NADP+ for each NADPH consumed. Count all three prostaglandin states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_hpgd import keto
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ProstaglandinReduction(Component):
    source = (
        "Q14914 426549 IDA and 426560 ISS. PMID 25619643, human PGR1 "
        "kinetics identify 15-keto-PGE2 among efficient NADPH-dependent "
        "substrates. Assume cytosolic access, buffered protons and a "
        "forward pulse. Match the 0.01 U/T reference HPGD capacity at "
        "unit enzyme, 0.01 U keto and 1 U NADPH in the dilute limit."
    )
    active: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * active * keto * reduced,
        per_cycle=[move(1, keto, product), move(1, reduced, oxidized)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_ptgr1", U)
product = cell.stock(cytosol, "13_14_dihydro_15_keto_pge2", U)
route = ProstaglandinReduction(active=active, keto=keto, product=product, reduced=nadph, oxidized=nadp)
supply = synthesis(active, 0.05 * U / T, source="Assume steady unit abundance.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative HPGD lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, product: 0 * U}


# PTGR1 (UniProt Q14914, RHEA:50584) supplies the cytosol pool read by
# ProstaglandinReduction.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PTGR1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
