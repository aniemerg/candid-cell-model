"""R-HSA-6809393. PMC303333 discusses recruitment of plakoglobin,
desmoplakin and intermediate filaments by the DSC1a cytoplasmic tail.
Select this splice form in differentiating epidermis. Supply
already adhesive DSC1a sites with opposing desmoglein and calcium
permissive. Assume one effective JUP site and one DSP anchoring
unit per plaque without molecular copy number inference.

At equal DSC1a and JUP vary desmoplakin availability and follow
pro-CDH1 access to JUP and periplakin occupancy. Count all occupied
states in DSC1a and JUP, the last two in DSP and only attached in
keratin contacts. Contact allocation does not remove filament mass.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_cdh1_cis import gamma as cis
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dsc3 import gamma, accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlaqueStep(BAF45Binding):
    source = (
        "Assume inner partners release first, with plaque assembly "
        "order chosen for bookkeeping. Borrow DSC3a contact capture "
        "1/(U T) and release 0.4/T for every step."
    )


class PlaqueRecruitment(Component):
    source = (
        "PMID 9049256 links junctional CDH1:JUP to desmosome organization "
        "in an epithelial line. Use lateral CDH1:JUP pairs as a local "
        "contact proxy. Assign facilitation to DSP recruitment as a "
        "hypothesis, without direct binding or transfer of junctional JUP. "
        "Retain baseline DSC1a kinetics. Assume doubling at 1 U cis pairs "
        "in the dilute regime. Compare boost zero at equal JUP to isolate "
        "facilitation from sequestration, reading keratin occupancy."
    )
    tail: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    basal = parameter(1 / (U * T), nonnegative=True)
    boost = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.4 / T, nonnegative=True)
    bind = cycle(rate=(basal + boost * contact) * tail * anchor,
                 per_cycle=[spend(1, tail), spend(1, anchor), form(1, bound)],
                 publish_extent=True)
    leave = cycle(rate=release * bound,
                  per_cycle=[spend(1, bound), form(1, tail), form(1, anchor)])


surface, dsp, paired, plaque, attached = stocks = tuple(
    cell.stock(cytosol, name, U) for name in
    ("adhesive_dsc1a", "free_desmoplakin_units", "dsc1a_jup", "dsc1a_jup_dsp", "dsc1a_jup_dsp_keratin")
)
parts: tuple[Component, ...] = (
    Access(pool=paired).named("dsc1a_jup_access"),
    Access(pool=plaque).named("dsc1a_plaque_access"),
    PlaqueRecruitment(tail=paired, anchor=dsp, contact=cis, bound=plaque).named("dsc1a_desmoplakin"),
    *(PlaqueStep(scaffold=base, partner=partner, assembled=product, release=0.4 / T).named(label)
      for base, partner, product, label in (
          (surface, gamma, paired, "dsc1a_plakoglobin"),
          (plaque, accessible, attached, "dsc1a_keratin"),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
