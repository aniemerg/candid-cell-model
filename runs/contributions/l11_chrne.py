"""Optional adult muscle receptor cohort in the shared sodium/potassium bath.

Use a separate extracellular ACh pulse. Cytosolic ACh made by ChAT cannot
gate the channel directly. Hold electrical driving directions fixed over
a short interval. This is ion accounting without a membrane potential.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l10_nak as pump
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndplateAssembly(Component):
    source = (
        "Q04844 rows 369810-11, PMC4600445 adult endplate receptors. "
        "One epsilon joins an alpha1 pair, beta1 and delta partner set. "
        "Assume stable pentamer after assembly. Pool occupation of both "
        "agonist sites and opening, with dissociation on closing. Ignore "
        "desensitization. Assume 1 T assembly at unit partner supply and "
        "fourfold faster reversible gating at unit ligand."
    )
    epsilon: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    activation = parameter(4 / (U * U * T), nonnegative=True)
    closing = parameter(4 / T, nonnegative=True)
    assemble = cycle(
        rate=assembly * epsilon * partners,
        per_cycle=[spend(1, epsilon), spend(1, partners), form(1, closed)],
    )
    bind = cycle(
        rate=activation * closed * ligand * ligand,
        per_cycle=[move(1, closed, opened), spend(2, ligand)],
    )
    close = cycle(rate=closing * opened, per_cycle=[move(1, opened, closed), form(2, ligand)])


class CationCurrent(Component):
    source = (
        "Assume independent inward Na and outward K requests, each at "
        "one fifth of l10_nak ion ceiling for one U open channels. "
        "No imposed Na:K coupling or current calibration. Minor ions omitted."
    )
    opened: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    k_i: Stock = reads_amount(U)
    k_o: Stock = reads_amount(U)
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    influx = flow(source=na_o, target=na_i, rate=permeability * opened * na_o, publish_total=True)
    efflux = flow(source=k_i, target=k_o, rate=permeability * opened * k_i, publish_total=True)


epsilon = cell.stock(cytosol, "available_chrne", U)
partners = cell.stock(cytosol, "muscle_achr_partner_sets", U)
closed = cell.stock(cytosol, "closed_adult_achr", U)
opened = cell.stock(cytosol, "open_adult_achr", U)
ligand = cell.stock(cytosol, "acetylcholine_outside", U)
gate = EndplateAssembly(
    epsilon=epsilon, partners=partners, closed=closed, ligand=ligand, opened=opened,
)
current = CationCurrent(
    opened=opened, na_i=pump.sodium_in, na_o=pump.sodium_out,
    k_i=pump.potassium_in, k_o=pump.potassium_out,
)
parts: tuple[Component, ...] = (gate, current)
start: dict[Stock, Quantity] = {s: 0 * U for s in (epsilon, partners, closed, opened, ligand)}
