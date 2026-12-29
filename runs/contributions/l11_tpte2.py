"""ER TPIP alpha can oppose VPS34 on accessible initiation membranes.

At fixed PITPNA delivery and ULK recruitment compare ATG2A lipid
transfer and client loading. A phosphate is recovered from each free
PI3P converted back to PI. Occupied and incorporated sites are spared.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_pi3p import pi, pi3p
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PatchDephosphorylation(Component):
    source = (
        "Q6XPS3 PMID 11716755 human TPIP alpha ER localization and "
        "in vitro PI3P 3-phosphatase activity. Assume access to the "
        "cytosolic ER initiation patch only in this conditional pulse. "
        "Select PI3P among measured substrates to match location. "
        "Borrow Sac2 1/T dilute hydrolysis at unit enzyme. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    clear = cycle(rate=activity * enzyme * substrate,
                  per_cycle=[move(1, substrate, product), form(1, released)], publish_extent=True)


enzyme = cell.stock(cytosol, "er_patch_accessible_tpip_alpha", U)
parts: tuple[Component, ...] = (
    PatchDephosphorylation(enzyme=enzyme, substrate=pi3p, product=pi, released=phosphate_c),
    synthesis(enzyme, 0 * U / T, source="Optional accessible ER TPIP alpha pulse."),
    degradation(enzyme, 0.05 / T, source="Borrow Sac2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
