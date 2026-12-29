"""P55039, RHEA:19669 and PMID 29915238 support DRG2 GTPase
activity and JMJD7 modification. Assume both forms have equal
hydrolytic activity. Borrow unassisted DRG1 kinetic parameters from
l12_drg1 (PMID 23711155, purified human DRG1). Locally assume
1 U GTP = 1 mM, 1 T = 1 minute. No DRG2 affinity measurement
or DFRP1 response inferred. Buffer Mg, K, water and protons.
Each turnover competes with eIF2B reload for one GTP. Hydroxylation
draws the same oxygen and 2-oxoglutarate as DRG1 modification.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_jmjd7 import DrgHydroxylation, active
from runs.contributions.l03_bbox1 import keto, succinate, gas
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DRG2Activity(Component):
    source = __doc__
    native: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.147 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(native, capacity=ceiling * native, grant=proportional)
    hydrolyze = cycle(rate=turnover * (native + hydroxy) * donor / (0.25 * U + donor),
                      per_cycle=[move(1, donor, product), form(1, pi)], publish_extent=True)


native = cell.stock(cytosol, "unmodified_drg2", U)
hydroxy = cell.stock(cytosol, "hydroxylated_drg2", U)
parts: tuple[Component, ...] = (
    DrgHydroxylation(active=active, client=native, modified=hydroxy, donor=keto,
                     oxygen=oxygen, acid=succinate, gas=gas).named("drg2_hydroxylation"),
    DRG2Activity(native=native, hydroxy=hydroxy, donor=gtp, product=gdp, pi=phosphate_c),
    synthesis(native, 0.0125 * U / T, source="Balance a total cohort of 0.25 U as for DRG1 abundance."),
    *(degradation(pool, 0.05 / T, source="Borrow JMJD7 lifetime of 20 T for both forms.")
      for pool in (native, hydroxy)),
)
start: dict[Stock, Quantity] = {native: 0.25 * U, hydroxy: 0 * U}
