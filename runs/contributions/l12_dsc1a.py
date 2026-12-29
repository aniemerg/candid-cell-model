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
from cellmodel import Component, Quantity, Stock, T, U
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


surface, dsp, paired, plaque, attached = stocks = tuple(
    cell.stock(cytosol, name, U) for name in
    ("adhesive_dsc1a", "free_desmoplakin_units", "dsc1a_jup", "dsc1a_jup_dsp", "dsc1a_jup_dsp_keratin")
)
parts: tuple[Component, ...] = (
    Access(pool=paired).named("dsc1a_jup_access"),
    Access(pool=plaque).named("dsc1a_plaque_access"),
    *(PlaqueStep(scaffold=base, partner=partner, assembled=product, release=0.4 / T).named(label)
      for base, partner, product, label in (
          (surface, gamma, paired, "dsc1a_plakoglobin"),
          (paired, dsp, plaque, "dsc1a_desmoplakin"),
          (plaque, accessible, attached, "dsc1a_keratin"),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
