"""Optional cytosolic ACOT1 competes with CPT1 and LPCAT4.
Compare PC formation at equal SCD5 input and follow ATP to AMP
as ACSL1 reactivates released oleate. One thioester hydrolysis
returns one CoA and one C18:1 chain with no nucleotide recovery.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l01_lipe import oleate
from runs.contributions.l03_acot7 import LongAcylHydrolysis
from runs.contributions.l06_scd5 import coa, oleoyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OleoylHydrolysis(LongAcylHydrolysis):
    source = (
        "Human-GEM 2.2 MAR00264 and UniProt Q86TX2. Select cytosolic "
        "ACOT1 with accessible C18:1 as sole modeled client. Transfer "
        "ACOT7 illustrative 1 U midpoint and 1/T turnover as a common "
        "long-chain comparison. Buffer water and proton."
    )


active = cell.stock(cytosol, "active_acot1", U)
parts: tuple[Component, ...] = (
    OleoylHydrolysis(enzyme=active, ester=oleoyl, acid=oleate, free=coa),
    synthesis(active, 0 * U/T, source="Optional cytosolic ACOT1 expression."),
    degradation(active, 0.05/T, source="Borrow ACOT7 effective lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# ACOT1 (UniProt Q86TX2, RHEA:16645) supplies the cytosol pool read by OleoylHydrolysis.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ACOT1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
