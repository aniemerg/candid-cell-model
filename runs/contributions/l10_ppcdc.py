"""Q96CD2 EC 4.1.1.36. Cytosolic PPCDC converts the PPCS product
to the existing COASY and PANK4 substrate. Lose the carboxyl carbon
of cysteine as CO2 and retain the sulfur. MAR04714 additionally assigns
pantetheine phosphorylation to PANK3 among alternatives. Treat this
specificity as unresolved in humans. When enabled, one turn after PANK4
releases Pi and spends ATP to restore phosphopantetheine.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l01_naa80 import donor
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l06_pank2 import pantothenate
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_pank3 import product, pank3
from runs.contributions.l10_pank4 import pantetheine, substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class PantetheineRecovery(Component):
    source = (
        "Human UniProt Q96CD2. Assume FMN-loaded sites and dilute "
        "1/(U T) clearance matching PPCS unit inputs. Use the residual "
        "l10_pank3 ATP-primed fraction after pantothenate binding for "
        "MAR04714. Optional 0.1/T salvage at saturating pantetheine "
        "would give 10% reference activity. Default off, unknown flux."
    )
    decarboxylase: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    salvage = parameter(0 / T, nonnegative=True)
    _unused = kinase * atp / (atp + 3.11 * (1 * U + inhibitor)) * (0.5 * U) / (0.5 * U + vitamin)
    release = cycle(rate=activity * decarboxylase * amino,
                    per_cycle=[move(1, amino, intermediate), form(1, co2)], publish_extent=True)
    restore = cycle(rate=salvage * _unused * thiol / (1 * U + thiol),
                    per_cycle=[move(1, thiol, intermediate), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_ppcdc", U)
reaction = PantetheineRecovery(decarboxylase=active, amino=product, intermediate=substrate,
                               co2=gas, kinase=pank3, thiol=pantetheine, vitamin=pantothenate,
                               inhibitor=donor, atp=atp_c, adp=adp_c)
# PPCDC (UniProt Q96CD2, RHEA:16793) supplies the cytosol pool read by PantetheineRecovery.
# Delay cytosolic competence by one effective folding step. Direct one chain to the free
# pool before assembly of 3 copies. Only the assembled pool supplies activity.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "PPCDC", active, 0.1 * U / T,
    source='Assume balanced maturation at 1 U active enzyme.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
start.update(expression_birth.start)
