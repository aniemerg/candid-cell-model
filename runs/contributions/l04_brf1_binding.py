"""A conditional AU-rich message cohort competes for initiation and decay.

R-HSA-450517 and PMID 12198173 motivate reversible ZFP36L1 association.
The FOS 3' untranslated region contains an instability element (Shaw
and Kamen 1986 for ARE-mediated instability, Shyu et al. 1989 for FOS).
Which RNA-binding protein predominates is context dependent. Assume
an exposed FOS element on the supplied TOX3-induced cohort. Suppress
new starts while retained, but allow prior starts to finish. Capture
and dissociation borrow the uncalibrated MAP1B cap-partner scales.
Pool remaining export steps into a 1 T delay, without declaring other
FOS expression or endogenous factor selectivity.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l04_brf1_decay as decay, l04_fos_cpsf3 as fos, l05_cap as cap, translation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AREExport(Component):
    source = "R-HSA-450517. Assume accessible exported messages enter a common cytosolic pool."
    nuclear: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(bound, capacity=ceiling * bound, grant=proportional)
    deliver = flow(source=nuclear, target=cytosolic, rate=transit * nuclear)


class AREBinding(cap.CapPartner):
    source = "R-HSA-450517. The template port represents a whole eligible message."


message = cell.stock(cytosol, "accessible_fos_mrna", U)
engaged = cell.stock(cytosol, "fos_ribosomes", U)
protein = cell.stock(cytosol, "new_fos_protein", U)
binding = AREBinding(cap=message, partner=decay.free, occupied=decay.bound)
parts: tuple[Component, ...] = (
    AREExport(nuclear=fos.ready, cytosolic=message, bound=decay.bound), binding,
    translation.Translation(
        message=message, free=translation.free, engaged=engaged, product=protein,
    ).named("fos_translation"),
)
start: dict[Stock, Quantity] = {message: 0 * U, engaged: 0 * U, protein: 0 * U}
