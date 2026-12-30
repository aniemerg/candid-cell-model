"""Supply cytosolic IP6 from defined IP4 isomers without pooling ER IP5.

Q13572 GO:0047325 EXP 407860-63 and human enzyme work PMCID PMC2244811
support 1-phosphorylation of Ins(3,4,5,6)P4. GO:0000825 IMP 407851
indicates a possible role in 6-phosphorylation of Ins(1,3,4,5)P4, but
does not establish direct catalysis. Expose that branch as a separate
optional hypothesis on the existing ITPKB product. Human UniProt
Q9H8X2 supplies IPPK specificity. Exclude pooled NUDT3 product of
unresolved positional identity. Assume forward net turnover, buffered
protons and negligible reverse phosphate transfer in this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_ippk import active as ippk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nudt4 import ip6
from runs.contributions.l12_itpkb import ip4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InositolPhosphorylation(Component):
    source = (
        "Low substrate approximation at 1 U/T for unit inputs. "
        "Vary the optional isomer coefficient independently. Reference "
        "excludes that path without claiming measured zero activity."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    alternate: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    position_one = parameter(1 / (U * U * T), nonnegative=True)
    position_six = parameter(0 / (U * U * T), nonnegative=True)
    # MAR06576. Same IPPK sites as l03_ippk. Use its 0.43 µM
    # midpoint at 1 µM/U for defined IP5 with little competing
    # unresolved IP5. Supply and retirement belong to l03_ippk.
    position_two = parameter(1 / (U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # IPPK Q9H8X2, human apparent Km 21 uM for ATP, PMID 12084730.
    # Assume 1000 micromolar per U for atp. Retain the original low-substrate slope.
    apparent_ippk_atp = parameter(0.021 * U, within=(1e-8, 100000))
    add_one = cycle(
        rate=position_one * first * four * atp,
        per_cycle=[spend(1, four), spend(1, atp), form(1, five), form(1, adp)],
        publish_extent=True,
    )
    add_six = cycle(
        rate=position_six * first * alternate * atp,
        per_cycle=[spend(1, alternate), spend(1, atp), form(1, five), form(1, adp)],
        publish_extent=True,
    )
    add_two = cycle(
        rate=(position_two * second * five * atp / (0.43 * U + five))
                 * apparent_ippk_atp / (apparent_ippk_atp + atp),
        per_cycle=[spend(1, five), spend(1, atp), form(1, six), form(1, adp)],
        publish_extent=True,
    )


itpk1 = cell.stock(cytosol, "active_itpk1", U)
four = cell.stock(cytosol, "inositol_3456_tetrakisphosphate", U)
five = cell.stock(cytosol, "inositol_13456_pentakisphosphate", U)
reaction = InositolPhosphorylation(first=itpk1, second=ippk, four=four, alternate=ip4,
                                   five=five, six=ip6, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(itpk1, 0.1 * U / T, source="Assume balanced supply."),
    degradation(itpk1, 0.1 / T, source="Match ITPKB lifetime of 10 T."),
)
# Small synthetic precursor cohort for downstream IP6K2.
start: dict[Stock, Quantity] = {itpk1: 1 * U, four: 0.1 * U, five: 0 * U}


# ITPK1 (UniProt Q13572, RHEA:12452) supplies the cytosol pool read by
# InositolPhosphorylation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ITPK1", itpk1, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
