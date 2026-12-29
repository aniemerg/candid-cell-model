"""CPX-8323 suggests two FXR1 proteins by paralogy. PMID 23555284
reports muscle isoform binding of p21 RNA and increased RNA upon
depletion in C2C12 cells, with human isoform rescue. Assume an
optional muscle homodimer mediates destabilization. Use rapid
binding equilibrium, leaving RNA available to CELF1 until turnover.
Assign no nuclease activity to FXR1. Decay machinery is buffered.
Compare monomer inputs for myogenic p21 completion and spent eIF2.
Count two monomers per pair and one retired RNA per inactivation.
No exchange with the separate FMRP-FXR1 cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_celf1_p21 as p21
from runs.contributions.l04_fmr1_dimer import FmrpPair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuscleTemplateLoss(Component):
    source = "Borrow 0.25/T message loss at saturation. Assume half response at 1 U of dimers."
    pair: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    turnover = parameter(0.25 / T, nonnegative=True)
    retire = flow(source=message, target=inactive, rate=turnover * message * pair / (1 * U + pair),
                  publish_total=True)


free = cell.stock(cytosol, "muscle_fxr1", U)
pair = cell.stock(cytosol, "muscle_fxr1_pair", U)
inactive = cell.stock(cytosol, "myogenic_cdkn1a_inactive", U)
parts: tuple[Component, ...] = (
    # Borrow FMRP pair formation (2/(U T) before symmetry correction) and 0.5/T loss of pairing.
    FmrpPair(free=free, pair=pair).named("muscle_fxr1_dimerization"),
    MuscleTemplateLoss(pair=pair, message=p21.template, inactive=inactive),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, inactive: 0 * U}
