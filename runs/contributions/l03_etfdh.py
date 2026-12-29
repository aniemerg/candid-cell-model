"""R-HSA-169270, Q16134. Mammalian ETF-QO structure PMC1637562.
Count one FAD and one [4Fe-4S] per new ETFDH. Assume matrix-face
arrival and FAD binding before cluster delivery for accounting.
The loaded enzyme enters both existing ETF redox routes. Retain the
two semiquinone to one quinone convention of l10_etf.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import LateCluster, machinery, small
from runs.contributions.l03_slc25a32 import inside
from runs.contributions.l10_etf import etfdh
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class EtfdhFad(Component):
    source = (
        "Borrow the unit FAD association slope of ETF reloading. "
        "One retained oxidized flavin per previously imported chain."
    )
    precursor: Stock = reads_amount(U)
    flavin: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=k * precursor * flavin,
                 per_cycle=[move(1, precursor, bound), spend(1, flavin)], publish_extent=True)


class EtfdhCluster(LateCluster):
    source = (
        "Adopt late matrix ISC coupling at one event/T with unit "
        "machinery, unit client and two [2Fe-2S]. Buffer reductant "
        "and assume prompt membrane association."
    )


apo = cell.stock(matrix, "apo_etfdh", U)
bound = cell.stock(matrix, "fad_etfdh_before_cluster", U)
parts: tuple[Component, ...] = (
    EtfdhFad(precursor=apo, flavin=inside, bound=bound),
    EtfdhCluster(machinery=machinery, small=small, apo=bound, holo=etfdh),
)
# Replace mature input with precursor, vary FAD and compare
# semiquinone retention and complex III onset. Each completed
# transfer withholds two small clusters from complex I loading.
# l10_etf now retires the holoenzyme at the measured hepatocyte
# half-lives of 483.947 and 480.115 h, PMID 29449567 row 1519, so a
# cohort completed here is replaced rather than kept for good.
start: dict[Stock, Quantity] = {apo: 0 * U, bound: 0 * U}
