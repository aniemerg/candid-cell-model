"""MAR02311 reduction is in l05_gondoate. PMC5806126 human
MCF7 cell lipid analysis distinguishes FADS1 delta-7 from the
FADS2 delta-8 route. Resolve both at the activated C20 substrate
as in the existing n-9 pathway. Only cis-8,11 enters the existing
Mead route. Compare C22:1 synthesis with shared reducing equivalents
limited. Count one C20 per product, one NADH and one O2 per step.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_gondoate import product
from runs.contributions.l05_mead import OmegaNineDesaturation, er, fads1, longer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EicosenoylBranch(OmegaNineDesaturation):
    source = (
        "Assume both minor n-9 activities share the illustrative "
        "delta-6 coefficient of 0.01/(U³ T), with no measured relative "
        "activity inferred from whole-cell product proportions."
    )


separated = cell.stock(cytosol, "cis_7_11_eicosadienoyl_coa", U)
parts: tuple[Component, ...] = (
    er.Access(pool=product).named("cis_11_eicosenoyl_access"),
    *(EicosenoylBranch(sites=sites, substrate=product, product=out, donor=er.nadh,
                       spent=er.nad, oxidant=er.oxygen, rate=0.01 / (U * U * U * T)).named(label)
      for sites, out, label in (
          (fads1, separated, "n9_delta7"), (er.fads2, longer, "n9_delta8"),
      )),
)
start: dict[Stock, Quantity] = {separated: 0 * U}
