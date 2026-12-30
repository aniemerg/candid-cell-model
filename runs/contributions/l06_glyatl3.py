"""At fixed SCD5 output vary GLYATL3. Compare MBOAT1 reacylation
and glycine available for tRNA charging. Each amide retains one
oleoyl group and one glycine, releasing one free CoA. Stop before
further amide processing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_scd5 import oleoyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class OleoylTransfer(Component):
    source = (
        "Q5SZD4 RHEA:19869 by similarity. PMC4847626 supplementary "
        "Table 3 mouse GLYATL3 with oleoyl-CoA and glycine. Assume "
        "conserved human activity and cytosolic access, uncertain "
        "localization. Use illustrative 1 U half responses and 1/T "
        "saturating turnover. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    conjugate = cycle(
        rate=turnover * enzyme * acyl / (1 * U + acyl) * amino / (1 * U + amino),
        per_cycle=[move(1, acyl, cofactor), spend(1, amino), form(1, product)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_glyatl3", U)
amide = cell.stock(cytosol, "n_oleoylglycine", U)
# GLYATL3 (UniProt Q5SZD4, RHEA:19869) supplies the cytosol pool read by OleoylTransfer.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "GLYATL3", active, 0 * U / T,
    source='Optional cytosol-accessible human cohort.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    OleoylTransfer(enzyme=active, acyl=oleoyl, amino=glycine, product=amide, cofactor=coa).named("glyatl3_oleoyltransfer"),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Assume 20 T lifetime as for GLYAT."),
)
start: dict[Stock, Quantity] = {active: 0 * U, amide: 0 * U}
start.update(expression_birth.start)
