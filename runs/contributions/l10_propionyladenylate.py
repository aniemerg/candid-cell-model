"""MAR04331. At matched acetate and CoA compare acetyl-CoA delivery
for NAA80 as propionate captures free ACSS2. One occupied site holds
a C3 unit and an adenylate. One ATP becomes AMP and PPi per completed
activation. Reverse CoA transfer releases CoA and retains AMP on site.
Distinct from ACSS3 and peroxisomal propionate. Mg and H+ buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_acss2 import active, coa, atp_c, amp, ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PropionateCapture(Component):
    source = (
        "Human ACSS2 PII S2212877824000346 reports very low propionate "
        "activity. Assume loading at 1% of l10_acss2 acetate scale, "
        "matched 1 U midpoints and 1.8/T transfer. Treat MAR04331 "
        "reversal as a sensitivity at 1% of forward capacity, not "
        "a measured equilibrium. Protect loaded sites as for acetate."
    )
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    entry = parameter(0.018 / T, nonnegative=True)
    transfer = parameter(1.8 / T, nonnegative=True)
    reverse = parameter(0.018 / T, nonnegative=True)
    load = cycle(rate=entry * enzyme * substrate / (1 * U + substrate) * atp / (1 * U + atp),
                 per_cycle=[move(1, enzyme, occupied), spend(1, substrate), spend(1, atp), form(1, ppi)],
                 publish_extent=True)
    ligate = cycle(rate=transfer * occupied * coa / (1 * U + coa),
                   per_cycle=[move(1, occupied, enzyme), move(1, coa, product), form(1, amp)],
                   publish_extent=True)
    recover = cycle(rate=reverse * enzyme * amp / (1 * U + amp) * product / (1 * U + product),
                    per_cycle=[move(1, enzyme, occupied), move(1, product, coa), spend(1, amp)],
                    publish_extent=True)


acid = cell.stock(cytosol, "propionate", U)
loaded = cell.stock(cytosol, "acss2_bound_propionyl_adenylate", U)
ester = cell.stock(cytosol, "propionyl_coa", U)
route = PropionateCapture(enzyme=active, occupied=loaded, substrate=acid, product=ester,
                           coa=coa, atp=atp_c, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {acid: 0 * U, loaded: 0 * U, ester: 0 * U}
