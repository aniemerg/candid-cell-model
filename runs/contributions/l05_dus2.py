"""Resolve the EPRS1-associated fraction of human DUS2.

R-HSA-6782296 and PMID 15994936 motivate association with EPRS1.
PMID 38680565 and PMC11046453 support human DUS2 reduction at U20
on a Val substrate. Free recombinant enzyme is active, so binding is
optional. Model recruitment by rapid equilibration on EPRS1 in excess
of the small DUS2 pulse. Neither partner is removed from its other uses.
Use one NADPH per U20, retaining FMN and buffering protons.

Compare no recruitment gain with a positive gain at fixed tRNA-Val
and NADPH. Follow NADPH competition with DUS1L and the supply of a
D20-selected cohort to VARS1. This branch counts only molecules charged
after editing, with no inference that unedited RNA cannot be charged.
Sum U20, D20 and charged D20. Count one valine per AMP plus PPi pair.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_pat1 import ProlineCharging, ligase
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation, synthesis


class ValineReduction(Component):
    source = (
        "Assume 1/T reduction at 0.05 U free DUS2 and unit NADPH. "
        "Half recruitment at 0.5 U EPRS1 (its reference pool). No "
        "measured enhancement assumed. Set gain to 1 for an illustrative "
        "doubling of effective capture by bound enzyme."
    )
    enzyme: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(20 / (U * U * T), nonnegative=True)
    gain = parameter(0, nonnegative=True)
    _effective = enzyme * (1 + gain * partner / (0.5 * U + partner))
    reduce = cycle(rate=activity * _effective * substrate * donor,
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


dus2 = cell.stock(cytosol, "active_dus2", U)
vars1 = cell.stock(cytosol, "active_vars1", U)
valine = cell.stock(cytosol, "valine", U)
substrate = cell.stock(cytosol, "trna_val_u20", U)
product = cell.stock(cytosol, "trna_val_d20", U)
charged = cell.stock(cytosol, "charged_trna_val_d20", U)
editing = ValineReduction(enzyme=dus2, partner=ligase, substrate=substrate,
                          product=product, donor=nadph, spent=nadp)


class ValineCharging(ProlineCharging):
    source = (
        "Human VARS1 EC 6.1.1.9. Borrow l06_pat1 aminoacylation "
        "stoichiometry and unit-input 1/T rate for cytosolic valine."
    )


charging = ValineCharging(ligase=vars1, free=valine, empty=product, charged=charged,
                          atp=atp_c, released=amp, phosphate=ppi)
# DUS2 (UniProt Q9NX74, RHEA:53336) supplies the cytosol pool read by ValineReduction.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "DUS2", dus2, 0.005 * U / T,
    source='Assume balanced supply at one tenth the EPRS1 pool.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    editing, charging,
    *expression_birth.parts,
    degradation(dus2, 0.1 / T, source="Assume 10 T active lifetime."),
    synthesis(vars1, 0.025 * U / T, source="Borrow EPRS1 arrival at 0.5 U."),
    degradation(vars1, 0.05 / T, source="Borrow EPRS1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    dus2: 0.05 * U, vars1: 0.5 * U, valine: 0 * U, substrate: 0 * U, product: 0 * U, charged: 0 * U,
}
start.update(expression_birth.start)
