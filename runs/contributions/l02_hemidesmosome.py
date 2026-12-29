"""R-HSA-2213192. Conditional basal epithelial adhesion.

PMID 24726610 recovered plectin, alpha6beta4 and laminin-332 in
human DJM-1 hemidesmosome fractions. Track a minimal linkage before
accessory plaque recruitment. In this scenario mobile IF-plectin
represents keratin-associated, beta4-competent plectin. An occupied
unit is unavailable for actin or nesprin-3 capture in l12_linc.
Assume one binding opportunity per partner, no force calculation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_linc import mobile
from runs.contributions.l02_laminin332 import secreted
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasalAdhesion(Component):
    source = (
        "Assume laminin ligation followed by plectin recruitment. "
        "Match nesprin-3 capture at unit partner and 5 T engaged "
        "lifetime. Assume twice as rapid ligand release when unlinked. "
        "Assembly order is illustrative."
    )
    integrin: Stock = reads_amount(U)
    laminin: Stock = reads_amount(U)
    ligated: Stock = reads_amount(U)
    plectin: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.4 / T, nonnegative=True)
    attach = parameter(1 / (U * T), nonnegative=True)
    detach = parameter(0.2 / T, nonnegative=True)
    ligate = cycle(rate=bind * integrin * laminin,
                   per_cycle=[move(1, integrin, ligated), spend(1, laminin)],
                   publish_extent=True)
    unbind = cycle(rate=release * ligated,
                   per_cycle=[move(1, ligated, integrin), form(1, laminin)])
    connect = cycle(rate=attach * ligated * plectin,
                    per_cycle=[move(1, ligated, anchored), spend(1, plectin)],
                    publish_extent=True)
    disconnect = cycle(rate=detach * anchored,
                       per_cycle=[move(1, anchored, ligated), form(1, plectin)])


receptor = cell.stock(cytosol, "basal_alpha6_beta4", U)
ligated = cell.stock(cytosol, "basal_alpha6_beta4_laminin332", U)
anchored = cell.stock(cytosol, "hemidesmosomal_if_link", U)
parts: tuple[Component, ...] = (
    BasalAdhesion(integrin=receptor, laminin=secreted, ligated=ligated,
                  plectin=mobile, anchored=anchored),
)
# Finite preassembled receptor cohort only on a basal epithelial pulse.
start: dict[Stock, Quantity] = {receptor: 0 * U, ligated: 0 * U, anchored: 0 * U}
