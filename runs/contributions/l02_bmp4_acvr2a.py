"""P12644. Does CRIM1 withholding of BMP4 spare ActRIIA?

PMC11346422 compiles low-nanomolar BMP4 binding to human ActRIIA-Fc.
Use accessible secreted BMP4 dimers from l02_crim1 with spare ALK3
chains. Assume the BMP2 receptor assembly order and retention upon
priming apply here. Fc measurements do not set intact membrane
complex affinities. Only the existing occupied cohort signals.

Vary CRIM1 at fixed pro-BMP4 and activin A. Compare ActRIIA
availability and SMAD1 versus SMAD2 output. Single and double hold
one dimer and one or two ALK3. Poised adds one ActRIIA pair. Track
primed pairs entering the existing exchangeable receptor pool by
activation extent, with two effective marks per receptor unit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_crim1 import ligand, bound, atp_c, adp_c
from runs.contributions.l06_acvr1c import two
from runs.contributions.l07_bmp2_assembly import BmpAssembly, RemodelerAccess, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BmpFourAssembly(BmpAssembly):
    source = "Match BMP2 2 T ALK3 and 1 T type II dwell and unit ATP priming for a supply comparison."


single, double, poised = states = tuple(cell.stock(cytosol, key, U) for key in (
    "bmp4_one_alk3", "bmp4_two_alk3", "bmp4_alk3_actriia_unprimed",
))
parts: tuple[Component, ...] = (
    BmpFourAssembly(ligand=ligand, chain=free, second=two, single=single, double=double,
                    poised=poised, active=bound, donor=atp_c, spent=adp_c),
    *(RemodelerAccess(pool=s).named(f"bmp4_assembly_access_{i}") for i, s in enumerate(states)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
