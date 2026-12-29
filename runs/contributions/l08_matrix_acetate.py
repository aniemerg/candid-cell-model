"""Human-GEM MAR05292 acetate exchange with the matrix.

Compare citrate synthase substrate and cytosolic acetylation during
an ACY1 pulse at fixed SIRT3. Transfer one C2 group each way. Include
activated acetate in acetyl-CoA in the balance. Assume strong proton
buffering, clamped pH and rapid outer-membrane equilibration.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_sirt3 import acetate as local
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l09_turnover import Access


class NeutralAcidTransfer(Component):
    source = (
        "doi:10.1152/physrev.1999.79.4.1127 isolated mitochondrial "
        "swelling supports neutral acetic acid permeability. Carrier "
        "identity unresolved. Model only passive passage. Assume pH "
        "7.2 cytosol, 7.8 matrix, pKa 4.76 and equal effective volumes. "
        "At 100/T for neutral molecules the dilute cytosolic pool "
        "equilibrates on the order of a few T. Fixed membrane area."
    )
    cyt: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    neutral_c = parameter(1 / (1 + 10 ** (7.2 - 4.76)), within=(0, 1))
    neutral_m = parameter(1 / (1 + 10 ** (7.8 - 4.76)), within=(0, 1))
    permeability = parameter(100 / T, nonnegative=True)
    entry = flow(source=cyt, target=matrix, rate=permeability * neutral_c * cyt, publish_total=True)
    exit_acid = flow(source=matrix, target=cyt, rate=permeability * neutral_m * matrix, publish_total=True)


parts: tuple[Component, ...] = (
    NeutralAcidTransfer(cyt=acetate, matrix=local),
    Access(pool=local).named("matrix_acetate_access"),
)
start: dict[Stock, Quantity] = {}
