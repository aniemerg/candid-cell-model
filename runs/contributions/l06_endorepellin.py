"""R-HSA-4088281 extracellular HSPG2 domain V and surface KDR.
At fixed ESM1 release vary intact endorepellin and compare receptor
phosphorylation and CADM4 occupancy. Count one receptor unit per
complex, one domain V in held and ternary, and one VEGFA dimer
in occupied and ternary. The isolated LG3 pool lacks LG1/2.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_esm1 import occupied, surface, vegf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndorepellinBinding(ProteoglycanRetention):
    source = (
        "PMID 23374253 LG1/2 binding to VEGFR2 Ig3-5, no VEGFA "
        "displacement. Assume one domain V per receptor unit and "
        "equal affinity before or after ligand capture. Use matrix "
        "contact 1 T encounter scale and 4 T residence. Assume no "
        "activation or uptake while inhibited in this short pulse."
    )


class LigandOnHeld(ProteoglycanRetention):
    source = (
        "Match l10_esm1 capture of VEGFA165 at unit inputs. Allow "
        "release even without activation, with illustrative 4 T dwell. "
        "Either ligand may leave the ternary state first."
    )


fragment, held, ternary = (cell.stock(cytosol, name, U) for name in (
    "external_endorepellin", "endorepellin_vegfr2", "endorepellin_vegfr2_vegfa165",
))
parts: tuple[Component, ...] = (
    EndorepellinBinding(core=surface, partner=fragment, bound=held).named("endorepellin_first"),
    EndorepellinBinding(core=occupied, partner=fragment, bound=ternary).named("endorepellin_second"),
    LigandOnHeld(core=held, partner=vegf, bound=ternary),
    Access(pool=fragment).named("endorepellin_access"),
    Access(pool=occupied).named("vegfa165_vegfr2_access"),
    Access(pool=held).named("endorepellin_vegfr2_access"),
    Access(pool=ternary).named("endorepellin_ternary_access"),
)
start: dict[Stock, Quantity] = {fragment: 0 * U, held: 0 * U, ternary: 0 * U}
