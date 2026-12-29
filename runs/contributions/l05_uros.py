"""P10746 RHEA:18965 PMID 18004775 human UROS, apparent Km
0.15 micromolar hydroxymethylbilane. This motivates saturation
of the type III reaction owned by l10_urod, without converting
enzyme mass or assay time into U or T. PMC2565751 supports
spontaneous closure of the same intermediate to type I. Assume
a slow 0.05/T leak versus the 1/T unit-enzyme dilute UROS scale.

PMID 7350915 human red cell lysates support competition at UROD.
Resolve residence for the type I cohort, leaving the existing type
III rate dependent on free dimer. Assume a 1 T unit encounter and
1 T processing, including four decarboxylations. Count one ring
in bound and one dimer unavailable to type III. Compare type III
supply to CPOX as UROS varies. No type I feed to that route."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, move
from runs.contributions.l10_urod import hmb, urod, gas
from runs.contributions.l09_turnover import Access


class IsomerPartition(Component):
    source = __doc__
    ring: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    copro: Stock = reads_amount(U)
    hmb: Stock = reads_amount(U)
    urod: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    spontaneous = parameter(0.05 / T, nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    finish = parameter(1 / T, nonnegative=True)
    cyclize = flow(source=hmb, target=ring, rate=spontaneous * hmb, publish_total=True)
    capture = cycle(rate=bind * ring * urod,
                    per_cycle=[move(1, ring, bound), spend(1, urod)])
    decarboxylate = cycle(rate=finish * bound,
                          per_cycle=[move(1, bound, copro), form(1, urod), form(4, gas)],
                          publish_extent=True)


ring = cell.stock(cytosol, "uroporphyrinogen_i", U)
bound = cell.stock(cytosol, "urod_uroporphyrinogen_i", U)
copro = cell.stock(cytosol, "coproporphyrinogen_i", U)
reaction = IsomerPartition(
    ring=ring,
    bound=bound,
    copro=copro,
    hmb=hmb,
    urod=urod,
    gas=gas,
)
parts: tuple[Component, ...] = (reaction, Access(pool=hmb).named("hmb_isomer_choice"),
    Access(pool=urod).named("urod_dimer_access"),)
start: dict[Stock, Quantity] = {
    ring: 0 * U,
    bound: 0 * U,
    copro: 0 * U,
}
