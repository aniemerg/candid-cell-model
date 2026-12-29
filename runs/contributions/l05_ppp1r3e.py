"""Q9H7J1 row 688070 (ISS). Rodent assays in PMID 15752363
motivate an optional human R3E cohort without assuming liver expression.
Reversibly recruit catalytic PPP1CA to supplied granule-localized
regulator. PP1 removes the activating phosphate from phosphorylase a.
Assume b is inactive in a low-AMP context and omit rephosphorylation
during the pulse. Retain both phosphorylase forms in the balance.

Use EC 2.4.1.1 to convert accessible linear residues and phosphate
to glucose 1-phosphate, competing with GAPDH for cytosolic phosphate.
One activating phosphate per catalytic subunit. Assume a 1 T timescale
for assembly, release and both reactions at unit amounts."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l10_glycogen import glycogen
from runs.contributions.l10_nak import phosphate_c


class GlycogenTargeting(Component):
    source = __doc__
    regulator: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    form_a: Stock = reads_amount(U)
    form_b: Stock = reads_amount(U)
    g1p: Stock = reads_amount(U)
    pp1: Stock = reads_amount(U)
    glycogen: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    loss = parameter(1 / T, nonnegative=True)
    phosphatase = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=binding * pp1 * regulator,
                    per_cycle=[spend(1, pp1), spend(1, regulator), form(1, active)])
    release = cycle(rate=loss * active,
                    per_cycle=[spend(1, active), form(1, pp1), form(1, regulator)])
    deactivate = cycle(
        rate=phosphatase * active * form_a,
        per_cycle=[spend(1, form_a), form(1, form_b), form(1, pi)], publish_extent=True,
    )
    shorten = cycle(
        rate=turnover * form_a * glycogen * pi,
        per_cycle=[spend(1, glycogen), spend(1, pi), form(1, g1p)], publish_extent=True,
    )


regulator = cell.stock(cytosol, "granule_ppp1r3e", U)
active = cell.stock(cytosol, "ppp1ca_r3e", U)
form_a = cell.stock(cytosol, "glycogen_phosphorylase_a", U)
form_b = cell.stock(cytosol, "glycogen_phosphorylase_b", U)
g1p = cell.stock(cytosol, "glucose_1_phosphate", U)
reaction = GlycogenTargeting(
    regulator=regulator,
    active=active,
    form_a=form_a,
    form_b=form_b,
    g1p=g1p,
    pp1=ppp1ca,
    glycogen=glycogen,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    regulator: 0 * U,
    active: 0 * U,
    form_a: 0 * U,
    form_b: 0 * U,
    g1p: 0 * U,
}
