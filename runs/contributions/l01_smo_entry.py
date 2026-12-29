"""R-HSA-5632668. PMC2779247, Shh-stimulated lateral trafficking
in mammalian cells. Transfer direction to a DHH-responsive receiving
cell. Follow activated, already phosphorylated SMO from the periciliary
membrane. Vary HHIP and compare GPR161 export and GLI2 tip recruitment.
Count surface, tagged surface, internal, ciliary and PKA-bound SMO once.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fbf1 import outside
from runs.contributions.l12_gpr161 import smo
from runs.contributions.l12_hhip import engaged, receptor


class LateralSmoEntry(Component):
    source = (
        "Approximate local relief of PTCH1 suppression by engaged fraction "
        "with 1 U background threshold for a competent patch. Assume "
        "intact cilia and permissive sterol access. Borrow FBF1 maximal "
        "escape scale for reverse transport. Ligand remains on PTCH1."
    )
    surface: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    crossing = parameter(1 / T, nonnegative=True)
    threshold = parameter(1 * U, within=(0.001, 1000))
    enter = flow(source=surface, target=inside,
                 rate=crossing * surface * occupied / (threshold + idle + occupied),
                 publish_total=True)


parts: tuple[Component, ...] = (
    Access(pool=outside).named("periciliary_smo_access"),
    LateralSmoEntry(surface=outside, inside=smo, idle=receptor, occupied=engaged),
)
start: dict[Stock, Quantity] = {}
