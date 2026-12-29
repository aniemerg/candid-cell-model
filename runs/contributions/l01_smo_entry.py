"""R-HSA-5632668. PMC2779247, Shh-stimulated lateral trafficking
in mammalian cells. Transfer direction to a DHH-responsive receiving
cell. Follow activated, already phosphorylated SMO from the periciliary
membrane. Vary HHIP and compare GPR161 export and GLI2 tip recruitment.
Count surface, tagged surface, internal, ciliary and PKA-bound SMO once.

PMID 30905400 Fig 4E, human fibroblast GLI1 and PTCH1 response
downstream of SMO and IFT tip accumulation motivate an effective
FAM149B1-dependent signaling increment. Its exact step is unknown.
Compare GLI1 at fixed SHH surface input. Each SHH contact retains
one PTCH1 and one dual-lipid ligand. No FAM149B1-SHH binding.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l11_shh import surface as ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l12_fbf1 import outside
from runs.contributions.l12_gpr161 import smo
from runs.contributions.l12_hhip import engaged, receptor


class ShhRecognition(SkaPairing):
    source = ("Borrow effective PTCH1 recognition from DHH and HHIP "
              "at 1/(U T) and 2 T residence. Use the apposed surface "
              "as ligand source, one effective PTCH1 per SHH.")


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
    shh: Stock = reads_amount(U)
    organization: Stock = reads_amount(U)
    crossing = parameter(1 / T, nonnegative=True)
    threshold = parameter(1 * U, within=(0.001, 1000))
    # Apply up to a twofold gain to accumulation of signaling-competent
    # SMO for either ligand. This lumps tip organization into net
    # availability without estimating physical transport from mRNA.
    _contacts = occupied + shh
    _gain = 1 + organization / (threshold + organization)
    enter = flow(source=surface, target=inside,
                 rate=crossing * surface * _contacts * _gain / (threshold + idle + _contacts),
                 publish_total=True)


complex_shh = cell.stock(cytosol, "apposed_ptch1_dual_shh", U)
organization = cell.stock(cilium, "available_fam149b1", U)
parts: tuple[Component, ...] = (
    ShhRecognition(first=receptor, second=ligand, pair=complex_shh),
    Access(pool=receptor).named("ptch1_ligand_access"),
    Access(pool=outside).named("periciliary_smo_access"),
    LateralSmoEntry(surface=outside, inside=smo, idle=receptor, occupied=engaged,
                    shh=complex_shh, organization=organization),
)
start: dict[Stock, Quantity] = {complex_shh: 0 * U, organization: 0 * U}
