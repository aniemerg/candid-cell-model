"""P03915 RHEA:29091. Human FASTKD5 junction processing,
doi:10.1093/nar/gkaf665. One precursor yields both ND5 and CYB
messages. Assume other processing factors sufficient and end
maturation rapid, with tail substrates buffered. Track translation
only from resolved messages for this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l03_trmt61b as mt
from runs.contributions.l03_fastkd5 import factor
from runs.contributions.l03_mtnd4 import partners as ready
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DistalSupply(Component):
    source = (
        "Borrow FASTKD5 1 T capture at unit pools and 1 T cleavage. "
        "Use ND4 translation coefficient and dilute assembly law. "
        "Assume one ND5 per complementary set, with no specific "
        "order of physical assembly or turnover during the pulse."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    cyb: Stock = reads_amount(U)
    ssu: Stock = reads_amount(U)
    lsu: Stock = reads_amount(U)
    material: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    translation = parameter(0.5 / (U * U * U * T), nonnegative=True)
    assembly = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * enzyme * precursor,
                 per_cycle=[spend(1, enzyme), spend(1, precursor), form(1, bound)])
    cut = cycle(rate=processing * bound,
                per_cycle=[spend(1, bound), form(1, enzyme), form(1, message), form(1, cyb)],
                publish_extent=True)
    translate = cycle(rate=translation * ssu * lsu * message * material,
                      per_cycle=[spend(1, material), form(1, protein)], publish_extent=True)
    join = cycle(rate=assembly * partners * protein,
                 per_cycle=[spend(1, partners), spend(1, protein), form(1, ready)], publish_extent=True)


precursor, bound, message, protein, partners = (
    cell.stock(matrix, name, U) for name in (
        "mt_nd5_cyb_junction", "fastkd5_nd5_cyb", "mature_mt_nd5",
        "new_mt_nd5_subunit", "complementary_sets_before_nd5_nd4_nd2_nd4l_v1_v2",
    )
)
route = DistalSupply(enzyme=factor, precursor=precursor, bound=bound, message=message,
                     cyb=mt.cyb[0], ssu=mt.small, lsu=mt.mature_large, material=mt.material,
                     protein=protein, partners=partners, ready=ready)
# At fixed junction input vary ATP6-CO3 competition. Cuts count both
# new templates, but finite peptide material need not yield equal proteins.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {x: 0 * U for x in (precursor, bound, message, protein, partners)}
